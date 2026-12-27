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


def _label(value: str) -> str:
    # Contig names, symbolic IDs and other non-sequence tokens remain case-sensitive.
    return value.upper() if value.isalpha() else value


def _aliases(v: Variant) -> dict[str, set[int]]:
    """Index original, site-wide VEP anchor-trim and pairwise minimal labels."""
    ref = v.ref.upper()
    alts = [_label(x) for x in v.alt]
    trim = all(x.isalpha() and x[0] == ref[0] for x in alts)
    owners: dict[str, set[int]] = {}
    for i, x in enumerate(alts, 1):
        names = {x, _minimal(ref, x)}
        if trim:
            names.add(x[1:] or "-")
        for name in names:
            owners.setdefault(name, set()).add(i)
    return owners


def _csq_rows(
    v: Variant, csq: str, columns: tuple[str, ...]
) -> Iterator[tuple[int, dict[str, str]]]:
    # Validate the whole site before yielding. A late conflicting row must
    # invalidate an earlier candidate before that candidate can be ranked.
    owners = _aliases(v)
    rows: list[tuple[str, str | None, dict[str, str]]] = []
    labels: dict[str, str] = {}
    by_number = "ALLELE_NUM" in columns
    by_label = "Allele" in columns
    for entry in csq.split(","):
        fields = entry.split("|")
        if len(fields) != len(columns):
            return
        row = dict(zip(columns, fields, strict=True))
        token = _label(row.get("Allele", ""))
        num = _clean(row.get("ALLELE_NUM"))
        if by_label and not _clean(token):
            return
        if num is not None:
            if not num.isascii() or not num.isdecimal() or num.startswith("0") or len(num) > 10:
                return
            if labels.setdefault(num, token) != token:
                return
        elif token not in owners:
            return
        rows.append((token, num, row))
    if by_number and labels and any(n is None for _, n, _ in rows):
        return
    if len(v.alt) == 1 and len(labels) > 1:
        # bcftools can retain every original Number=. row on a split child.
        matches = [n for n, t in labels.items() if t in owners]
        if len(matches) != 1 or labels[matches[0]] != _label(v.alt[0]):
            return
        for _, n, row in rows:
            if n == matches[0]:
                yield 1, row
        return
    # Without usable indices, two labels mapping to one ALT may be different
    # source alleles. Never resolve that collision by taking the higher impact.
    candidates: dict[int, set[str]] = {}
    for token, num, _ in rows:
        if num is None:
            for i in owners[token]:
                candidates.setdefault(i, set()).add(token)
        elif int(num) > len(v.alt) or (by_label and int(num) not in owners.get(token, set())):
            return
    for token, num, row in rows:
        if num is not None:
            yield int(num), row
        elif len(owners[token]) == 1:
            i = next(iter(owners[token]))
            if len(candidates[i]) == 1:
                yield i, row


def _effects(v: Variant) -> dict[int, list[FunctionalAnnotation]]:
    result: dict[int, list[FunctionalAnnotation]] = {}
    ann = v.info.get("ANN")
    if isinstance(ann, str):
        literal = {_label(x): i for i, x in enumerate(v.alt, 1)}
        for record in ann.split(","):
            parts = record.split("|", 7)
            i = literal.get(_label(parts[0]))
            if i is not None and len(parts) >= 4:
                result.setdefault(i, []).append(
                    FunctionalAnnotation(
                        "ANN",
                        _clean(v.text(parts[3])),
                        _clean(parts[2].upper()),
                        _clean(v.text(parts[6])) if len(parts) > 6 else None,
                        _clean(v.text(parts[1])),
                    )
                )
    csq = v.info.get("CSQ")
    spec = v.header.schema.get("CSQ")
    if isinstance(csq, str) and spec:
        for index, fields in _csq_rows(v, csq, spec.fields):
            result.setdefault(index, []).append(
                FunctionalAnnotation(
                    "CSQ",
                    _clean(v.text(fields.get("SYMBOL", ""))),
                    _clean(fields.get("IMPACT", "").upper()),
                    _clean(v.text(fields.get("Feature", ""))),
                    _clean(v.text(fields.get("Consequence", ""))),
                )
            )
    return result


def _select_effect(
    a: AlleleView, effects: Iterable[FunctionalAnnotation]
) -> tuple[FunctionalAnnotation, bool]:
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
        (e for e in effects if not gene or e.gene == gene),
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
        return FunctionalAnnotation("INFO", impact=impact), any(
            k in v.info for k in ("GENE", "GENEINFO", "ANN", "CSQ")
        )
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
    return _annotate(a, actionable_genes, _effects(v).get(a.alt_index, []))


def _annotate(
    a: AlleleView, actionable_genes: frozenset[str], effects: Iterable[FunctionalAnnotation]
) -> AnnotatedVariant:
    v = a.variant
    effect, unresolved = _select_effect(a, effects)
    clnsig = a.value("CLNSIG")
    review = a.value("CLNREVSTAT")
    geneinfo = a.value("GENEINFO")
    if geneinfo and (clnsig or review):
        symbols = {
            v.text(x.partition(":")[0]).upper() for x in geneinfo.replace("|", ",").split(",")
        }
        if len(symbols) != 1 or (effect.gene and effect.gene.upper() not in symbols):
            clnsig = review = None
            unresolved = True
    depth = v.info.get("DP")
    if v.is_multiallelic and "CLNSIG" in v.info and clnsig is None:
        unresolved = True
    return AnnotatedVariant(
        a,
        classify_variant_type(v.ref, (a.alt,)),
        effect,
        v.text(clnsig).lower() if clnsig else None,
        v.text(review) if review else None,
        int(depth)
        if isinstance(depth, str) and depth.isascii() and depth.isdecimal() and len(depth) <= 10
        else None,
        v.info.get("DB") is True,
        bool(effect.gene and effect.gene.upper() in actionable_genes),
        unresolved,
    )


def annotate_variants(
    variants: Iterable[Variant | AlleleView],
    actionable_genes: frozenset[str] = DEFAULT_ACTIONABLE_GENES,
    af_field: str = "AF",
) -> Iterator[AnnotatedVariant]:
    previous: Variant | None = None
    index: dict[int, list[FunctionalAnnotation]] = {}
    for item in variants:
        v = item if isinstance(item, Variant) else item.variant
        if v is not previous:
            index = _effects(v)
            previous = v
        views: Iterable[AlleleView] = (
            decompose_multiallelic(item, af_field) if isinstance(item, Variant) else (item,)
        )
        for a in views:
            yield _annotate(a, actionable_genes, index.get(a.alt_index, []))
