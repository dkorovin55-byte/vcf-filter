from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

from vcf_filter.annotation import AnnotatedVariant

CLNSIG_WEIGHTS: dict[str, float] = {
    "pathogenic": 45.0,
    "likely_pathogenic": 35.0,
    "uncertain_significance": 10.0,
    "likely_benign": -10.0,
    "benign": -20.0,
}

IMPACT_WEIGHTS: dict[str, float] = {
    "HIGH": 25.0,
    "MODERATE": 15.0,
    "LOW": 5.0,
    "MODIFIER": 0.0,
}


@dataclass(frozen=True, slots=True)
class ScoredVariant:
    """Annotated variant with a deterministic priority score and explanation."""

    annotated: AnnotatedVariant
    score: float
    tier: str
    reasons: tuple[str, ...]


def assign_tier(score: float) -> str:
    """Map numeric priority score (0-100) to a categorical tier."""
    if score >= 80.0:
        return "CRITICAL"
    if score >= 60.0:
        return "HIGH"
    if score >= 35.0:
        return "MEDIUM"
    return "LOW"


def score_variant(annotated: AnnotatedVariant) -> ScoredVariant:
    """Compute a reproducible 0-100 priority score with per-factor reasons."""
    score = 0.0
    reasons: list[str] = []

    if annotated.clnsig and annotated.clnsig in CLNSIG_WEIGHTS:
        pts = CLNSIG_WEIGHTS[annotated.clnsig]
        score += pts
        reasons.append(f"CLNSIG={annotated.clnsig} ({pts:+.0f})")

    if annotated.impact and annotated.impact in IMPACT_WEIGHTS:
        pts = IMPACT_WEIGHTS[annotated.impact]
        if pts != 0:
            score += pts
            reasons.append(f"IMPACT={annotated.impact} ({pts:+.0f})")

    af = annotated.variant.min_af
    if af is None:
        score += 5.0
        reasons.append("AF=missing (+5)")
    elif af < 0.001:
        score += 20.0
        reasons.append(f"AF<0.001 ({af:g}, +20)")
    elif af < 0.01:
        score += 12.0
        reasons.append(f"AF<0.01 ({af:g}, +12)")
    elif af < 0.05:
        score += 5.0
        reasons.append(f"AF<0.05 ({af:g}, +5)")

    qual = annotated.variant.qual
    if qual is not None:
        if qual >= 80.0:
            score += 5.0
            reasons.append("QUAL>=80 (+5)")
        elif qual >= 50.0:
            score += 3.0
            reasons.append("QUAL>=50 (+3)")

    if annotated.is_actionable_gene:
        score += 5.0
        reasons.append(f"actionable_gene={annotated.gene} (+5)")

    clamped = max(0.0, min(100.0, round(score, 2)))
    return ScoredVariant(
        annotated=annotated,
        score=clamped,
        tier=assign_tier(clamped),
        reasons=tuple(reasons),
    )


def score_variants(variants: Iterable[AnnotatedVariant]) -> Iterator[ScoredVariant]:
    """Stream ScoredVariant objects from an iterable of AnnotatedVariant objects."""
    for annotated in variants:
        yield score_variant(annotated)