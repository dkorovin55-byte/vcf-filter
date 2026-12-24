from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

from vcf_filter.models import Variant

# Curated subset of clinically actionable genes (e.g., ACMG SF / hereditary panels)
DEFAULT_ACTIONABLE_GENES: frozenset[str] = frozenset(
    {
        "BRCA1",
        "BRCA2",
        "TP53",
        "CFTR",
        "PCSK9",
        "MLH1",
        "MSH2",
        "APC",
        "LDLR",
        "MECP2",
    }
)


@dataclass(frozen=True, slots=True)
class AnnotatedVariant:
    """Variant enriched with normalized functional and clinical annotations."""

    variant: Variant
    variant_type: str
    gene: str | None
    impact: str | None
    clnsig: str | None
    depth: int | None
    in_dbsnp: bool
    is_actionable_gene: bool


def classify_variant_type(ref: str, alt: tuple[str, ...]) -> str:
    """Classify variant as SNV, INDEL, MNV, MULTIALLELIC, or UNKNOWN."""
    if not alt:
        return "UNKNOWN"
    if len(alt) > 1:
        return "MULTIALLELIC"

    allele = alt[0]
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


def annotate_variant(
    variant: Variant,
    actionable_genes: frozenset[str] = DEFAULT_ACTIONABLE_GENES,
) -> AnnotatedVariant:
    """Extract normalized annotations for a single Variant."""
    gene = variant.gene
    impact_raw = _clean_str(variant.info.get("IMPACT"))
    impact = impact_raw.upper() if impact_raw else None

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
    )


def annotate_variants(
    variants: Iterable[Variant],
    actionable_genes: frozenset[str] = DEFAULT_ACTIONABLE_GENES,
) -> Iterator[AnnotatedVariant]:
    """Stream AnnotatedVariant objects from an iterable of Variant objects."""
    for variant in variants:
        yield annotate_variant(variant, actionable_genes=actionable_genes)