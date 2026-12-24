from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

from vcf_filter.models import Variant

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
class AnnotatedVariant:
    """Variant enriched with normalized functional, clinical, and frequency annotations."""

    variant: Variant
    variant_type: str
    gene: str | None
    impact: str | None
    clnsig: str | None
    depth: int | None
    in_dbsnp: bool
    is_actionable_gene: bool
    min_af: float | None = None
    af_field: str = "AF"


def classify_variant_type(ref: str, alt: tuple[str, ...]) -> str:
    """Classify variant per VCF 4.2/4.3 rules (SNV, INDEL, MNV, SV, BND, SPANNING_DEL, MULTIALLELIC)."""
    if not alt:
        return "UNKNOWN"
    if len(alt) > 1:
        return "MULTIALLELIC"

    allele = alt[0]
    if allele == "*":
        return "SPANNING_DEL"
    if allele.startswith("<") and allele.endswith(">"):
        return "SV"
    if "[" in allele or "]" in allele:
        return "BND"
    if len(ref) == 1 and len(allele) == 1:
        return "SNV"
    if len(ref) != len(allele):
        return "INDEL"
    return "MNV"


def _clean_str(value: str | bool | None) -> str | None:
    if not isinstance(value, str):
        return None
    cleaned = value.strip()
    return None if not cleaned or cleaned == "." else cleaned


def _parse_int(value: str | bool | None) -> int | None:
    raw = _clean_str(value)
    if raw is None:
        return None
    try:
        return int(raw)
    except ValueError:
        return None


def parse_snpeff_ann(raw_ann: str | bool | None) -> tuple[str | None, str | None]:
    """Extract (gene, highest_impact) from standard SnpEff INFO/ANN records."""
    cleaned = _clean_str(raw_ann)
    if cleaned is None:
        return None, None

    best_rank = -1
    best_gene: str | None = None
    best_impact: str | None = None

    for entry in cleaned.split(","):
        parts = entry.split("|")
        if len(parts) < 4:
            continue
        impact_token = parts[2].strip().upper()
        gene_token = parts[3].strip() or None
        rank = _IMPACT_RANK.get(impact_token, 0)

        if rank > best_rank or (rank == best_rank and best_gene is None and gene_token is not None):
            best_rank = rank
            best_impact = impact_token if impact_token in _IMPACT_RANK else None
            best_gene = gene_token

    return best_gene, best_impact


def annotate_variant(
    variant: Variant,
    actionable_genes: frozenset[str] = DEFAULT_ACTIONABLE_GENES,
    af_field: str = "AF",
) -> AnnotatedVariant:
    """Extract normalized annotations and cached min_af for a single Variant."""
    gene = variant.gene
    impact_raw = _clean_str(variant.info.get("IMPACT"))
    impact = impact_raw.upper() if impact_raw else None

    if gene is None or impact is None:
        ann_gene, ann_impact = parse_snpeff_ann(variant.info.get("ANN"))
        if gene is None:
            gene = ann_gene
        if impact is None:
            impact = ann_impact

    clnsig_raw = _clean_str(variant.info.get("CLNSIG"))
    clnsig = clnsig_raw.lower().replace(" ", "_") if clnsig_raw else None

    return AnnotatedVariant(
        variant=variant,
        variant_type=classify_variant_type(variant.ref, variant.alt),
        gene=gene,
        impact=impact,
        clnsig=clnsig,
        depth=_parse_int(variant.info.get("DP")),
        in_dbsnp=bool(variant.info.get("DB", False)),
        is_actionable_gene=bool(gene and gene.upper() in actionable_genes),
        min_af=variant.get_min_af(af_field),
        af_field=af_field,
    )


def annotate_variants(
    variants: Iterable[Variant],
    actionable_genes: frozenset[str] = DEFAULT_ACTIONABLE_GENES,
    af_field: str = "AF",
) -> Iterator[AnnotatedVariant]:
    """Stream AnnotatedVariant objects from an iterable of Variant objects."""
    for variant in variants:
        yield annotate_variant(
            variant,
            actionable_genes=actionable_genes,
            af_field=af_field,
        )