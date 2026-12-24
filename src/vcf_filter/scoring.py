from __future__ import annotations

import re
from collections.abc import Iterable, Iterator
from dataclasses import dataclass

from vcf_filter.annotation import AnnotatedVariant

CLNSIG_WEIGHTS: dict[str, float] = {
    "pathogenic": 45.0,
    "pathogenic/likely_pathogenic": 40.0,
    "likely_pathogenic": 35.0,
    "conflicting_classifications_of_pathogenicity": 10.0,
    "conflicting_interpretations_of_pathogenicity": 10.0,
    "uncertain_significance": 10.0,
    "likely_benign": -10.0,
    "benign/likely_benign": -15.0,
    "benign": -20.0,
}

IMPACT_WEIGHTS: dict[str, float] = {
    "HIGH": 25.0,
    "MODERATE": 15.0,
    "LOW": 5.0,
    "MODIFIER": 0.0,
}

_CLNSIG_SPLIT_RE = re.compile(r"[|,/]+")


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


def resolve_clnsig_weight(clnsig: str | None) -> float | None:
    """Resolve exact and compound ClinVar CLNSIG terms to a deterministic weight."""
    if not clnsig:
        return None
    if clnsig in CLNSIG_WEIGHTS:
        return CLNSIG_WEIGHTS[clnsig]
    if "conflicting" in clnsig:
        return 10.0

    tokens = [t.strip() for t in _CLNSIG_SPLIT_RE.split(clnsig) if t.strip()]
    weights = [CLNSIG_WEIGHTS[t] for t in tokens if t in CLNSIG_WEIGHTS]
    if not weights:
        return None

    has_pathogenic = any(w >= 35.0 for w in weights)
    has_benign = any(w <= -10.0 for w in weights)
    if has_pathogenic and has_benign:
        return 10.0
    if has_pathogenic:
        return max(weights)
    if has_benign:
        return min(weights)
    return max(weights)


def score_variant(annotated: AnnotatedVariant) -> ScoredVariant:
    """Compute a reproducible 0-100 biological triage score (QC metrics like QUAL stay in filters)."""
    score = 0.0
    reasons: list[str] = []

    clnsig_pts = resolve_clnsig_weight(annotated.clnsig)
    if clnsig_pts is not None:
        score += clnsig_pts
        reasons.append(f"CLNSIG={annotated.clnsig} ({clnsig_pts:+.0f})")

    if annotated.impact and annotated.impact in IMPACT_WEIGHTS:
        pts = IMPACT_WEIGHTS[annotated.impact]
        if pts != 0:
            score += pts
            reasons.append(f"IMPACT={annotated.impact} ({pts:+.0f})")

    af = annotated.min_af
    if af is None:
        score += 5.0
        reasons.append(f"{annotated.af_field}=missing (+5)")
    elif af < 0.001:
        score += 20.0
        reasons.append(f"{annotated.af_field}<0.001 ({af:g}, +20)")
    elif af < 0.01:
        score += 12.0
        reasons.append(f"{annotated.af_field}<0.01 ({af:g}, +12)")
    elif af < 0.05:
        score += 5.0
        reasons.append(f"{annotated.af_field}<0.05 ({af:g}, +5)")

    if annotated.is_actionable_gene:
        score += 10.0
        reasons.append(f"actionable_gene={annotated.gene} (+10)")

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