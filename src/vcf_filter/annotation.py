from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

from .alleles import PLACEHOLDERS, AlleleView, decompose_multiallelic
from .models import Variant

# Curated subset of clinically actionable genes strictly present in ACMG SF v3.2
DEFAULT_ACTIONABLE_GENES: frozenset[str] = frozenset(
    {
        "APC",
        "APOB",
        "BRCA1",
        "BRCA2",
        "FBN1",
        "LDLR",
        "LMNA",
        "MLH1",
        "MSH2",
        "MSH6",
        "MYH7",
        "PALB2",
        "PCSK9",
        "PMS2",
        "PTEN",
        "RYR1",
        "SCN5A",
        "TP53",
    }
)

_IMPACT_RANK: dict[str, int] = {
    "HIGH": 4,
    "MODERATE": 3,
    "LOW": 2,
    "MODIFIER": 1,
}


@dataclass(frozen=True, slots=True)
class FunctionalAnnotation:
    source: str
    gene: str | None = None
    impact: str | None = None
    transcript: str | None = None
    consequence: str | None = None


@dataclass(frozen=True, slots=True)
class AnnotatedVariant:
    allele: AlleleView
    variant_type: str
    effect: FunctionalAnnotation
    clnsig: str | None
    review_status: str | None
    depth: int | None
    in_dbsnp: bool
    is_actionable_gene: bool
    unresolved: bool

    @property
    def variant(self) -> Variant:
        return self.allele.variant

    @property
    def gene(self) -> str | None:
        return self.effect.gene

    @property
    def impact(self) -> str | None:
        return self.effect.impact

    @property
    def min_af(self) -> float | None:
        """Compatibility alias for the current ALT frequency."""
        return self.allele.af

    @property
    def af_field(self) -> str:
        return self.allele.af_field


def classify_variant_type(ref: str, alt: tuple[str, ...]) -> str:
    if not alt:
        return "UNKNOWN"
    if len(alt) > 1:
        return "MULTIALLELIC"
    a = alt[0]
    if a in PLACEHOLDERS:
        return "NON_REF"
    if a == "*":
        return "SPANNING_DEL"
    if a.startswith("<") and a.endswith(">"):
        return "SV"
    if "[" in a or "]" in a or (len(a) > 1 and (a.endswith(".") or a.startswith("."))):
        return "BND"
    if len(ref) != len(a):
        return "INDEL"
    return "SNV" if len(ref) == 1 else "MNV"


def _clean(raw: str | None) -> str | None:
    return None if raw is None or raw.strip() in ("", ".") else raw.strip()


def _minimal(ref: str, alt: str) -> str:
    """Trim common sequence for VEP. Use only for unambiguous matching."""
    if not alt.isalpha():
        return alt
    left = 0
    stop = min(len(ref), len(alt))
    while left < stop and ref[left] == alt[left]:
        left += 1
    right = 0
    while right < stop - left and ref[-1 - right] == alt[-1 - right]:
        right += 1
    return alt[left : len(alt) - right] or "-"


def _csq_rows(a: AlleleView, csq: str, columns: tuple[str, ...]) -> Iterator[dict[str, str]]:
    """Match transcript rows without trusting a stale ALLELE_NUM after splitting."""
    v = a.variant
    records = [record.split("|") for record in csq.split(",")]
    aliases = {a.alt, _minimal(v.ref, a.alt)}
    number = str(a.alt_index)
    if "ALLELE_NUM" in columns:
        # Number=. may preserve the original CSQ for every child of a split site.
        # Check that each original index has only one allele label.
        labels: dict[str, str] = {}
        num_index = columns.index("ALLELE_NUM")
        allele_index = columns.index("Allele") if "Allele" in columns else None
        for record in records:
            num = _clean(record[num_index]) if num_index < len(record) else None
            if num is None:
                continue
            token = (
                record[allele_index]
                if allele_index is not None and allele_index < len(record)
                else ""
            )
            if not num.isascii() or not num.isdecimal() or num.startswith("0"):
                return
            if labels.setdefault(num, token) != token:
                return
        if len(v.alt) == 1 and len(labels) > 1:
            # Recover only an unambiguous literal match. A minimized indel
            # alone cannot identify its original allele after splitting.
            candidates = [n for n, label in labels.items() if label in aliases]
            if len(candidates) != 1 or labels[candidates[0]] != a.alt:
                return
            number = candidates[0]

    for record in records:
        fields = dict(zip(columns, record, strict=False))
        token = fields.get("Allele", "")
        num = _clean(fields.get("ALLELE_NUM"))
        if num is not None:
            if num == number and ("Allele" not in columns or token in aliases):
                yield fields
        elif token in aliases and not any(
            token in (alt, _minimal(v.ref, alt))
            for i, alt in enumerate(v.alt, 1)
            if i != a.alt_index
        ):
            yield fields


def _effects(a: AlleleView) -> Iterator[FunctionalAnnotation]:
    v = a.variant
    ann = v.info.get("ANN")
    if isinstance(ann, str):
        for record in ann.split(","):
            parts = record.split("|", 7)
            if len(parts) >= 4 and parts[0] == a.alt:
                yield FunctionalAnnotation(
                    "ANN",
                    _clean(v.text(parts[3])),
                    _clean(parts[2].upper()),
                    _clean(v.text(parts[6])) if len(parts) > 6 else None,
                    _clean(v.text(parts[1])),
                )
    csq = v.info.get("CSQ")
    spec = v.header.schema.get("CSQ")
    if isinstance(csq, str) and spec:
        for fields in _csq_rows(a, csq, spec.fields):
            yield FunctionalAnnotation(
                "CSQ",
                _clean(v.text(fields.get("SYMBOL", ""))),
                _clean(fields.get("IMPACT", "").upper()),
                _clean(v.text(fields.get("Feature", ""))),
                _clean(v.text(fields.get("Consequence", ""))),
            )


def _select_effect(a: AlleleView) -> tuple[FunctionalAnnotation, bool]:
    v = a.variant
    gene = _clean(v.text(a.value("GENE") or ""))
    impact = _clean((a.value("IMPACT") or "").upper())
    source = "INFO"
    geneinfo = a.value("GENEINFO")
    if gene is None and geneinfo and "|" not in geneinfo and "," not in geneinfo:
        gene = _clean(v.text(geneinfo.partition(":")[0]))
        source = "GENEINFO"
    if gene and impact and source == "INFO":
        return FunctionalAnnotation(source, gene, impact), False
    # Accept a complete transcript row only. Never splice columns across genes.
    best = max(
        (e for e in _effects(a) if not gene or e.gene == gene),
        key=lambda e: (_IMPACT_RANK.get(e.impact or "", 0), bool(e.gene)),
        default=None,
    )
    if best:
        return best, False
    has_input = any(k in v.info for k in ("ANN", "CSQ", "GENE", "IMPACT", "GENEINFO"))
    if gene:
        return FunctionalAnnotation(source, gene), has_input and (
            "ANN" in v.info or "CSQ" in v.info or bool(impact)
        )
    if impact:
        return FunctionalAnnotation("INFO", impact=impact), False
    return FunctionalAnnotation("none"), has_input


def annotate_variant(
    variant: Variant | AlleleView,
    actionable_genes: frozenset[str] = DEFAULT_ACTIONABLE_GENES,
    af_field: str = "AF",
) -> AnnotatedVariant:
    if isinstance(variant, Variant):
        if len(variant.alt) != 1 or variant.alt[0] in PLACEHOLDERS:
            raise ValueError("Use annotate_variants for multiallelic or non-variant records")
        a = next(decompose_multiallelic(variant, af_field))
    else:
        a = variant
    v = a.variant
    effect, unresolved = _select_effect(a)
    clnsig = a.value("CLNSIG")
    review = a.value("CLNREVSTAT")
    depth = v.info.get("DP")
    if v.is_multiallelic and "CLNSIG" in v.info and clnsig is None:
        unresolved = True
    return AnnotatedVariant(
        a,
        classify_variant_type(v.ref, (a.alt,)),
        effect,
        clnsig.lower().replace(" ", "_") if clnsig else None,
        v.text(review) if review else None,
        int(depth) if isinstance(depth, str) and depth.isdecimal() and len(depth) <= 10 else None,
        v.info.get("DB") is True,
        bool(effect.gene and effect.gene.upper() in actionable_genes),
        unresolved,
    )


def annotate_variants(
    variants: Iterable[Variant | AlleleView],
    actionable_genes: frozenset[str] = DEFAULT_ACTIONABLE_GENES,
    af_field: str = "AF",
) -> Iterator[AnnotatedVariant]:
    for item in variants:
        if isinstance(item, Variant):
            for a in decompose_multiallelic(item, af_field):
                yield annotate_variant(a, actionable_genes)
        else:
            yield annotate_variant(item, actionable_genes)
