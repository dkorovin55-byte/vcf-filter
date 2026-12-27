from __future__ import annotations

import re
from collections.abc import Iterable, Iterator
from dataclasses import dataclass

from vcf_filter.annotation import AnnotatedVariant

SCORING_VERSION = "2.1"

CLNSIG_WEIGHTS: dict[str, float] = {
    "pathogenic": 45.0,
    "pathogenic/likely_pathogenic": 40.0,
    "likely_pathogenic": 35.0,
    "conflicting_classifications_of_pathogenicity": 10.0,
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
    # Low penetrance labels are distinct ClinVar terms, outside model 2.1.
    clnsig = re.sub(
        r"(?i)\b(likely_pathogenic|pathogenic),[ _]*low[ _]penetrance\b",
        r"\1_low_penetrance",
        clnsig,
    )
    terms = {x.strip().lower().replace(" ", "_") for x in _CLNSIG_SPLIT_RE.split(clnsig)}
    if any(x.startswith("conflicting_") for x in terms):
        return CLNSIG_WEIGHTS["conflicting_classifications_of_pathogenicity"]
    pathogenic = terms & {"pathogenic", "likely_pathogenic"}
    benign = terms & {"benign", "likely_benign"}
    if pathogenic and benign:
        return CLNSIG_WEIGHTS["conflicting_classifications_of_pathogenicity"]
    if len(pathogenic) == 2:
        return CLNSIG_WEIGHTS["pathogenic/likely_pathogenic"]
    if len(benign) == 2:
        return CLNSIG_WEIGHTS["benign/likely_benign"]
    if pathogenic or benign:
        return CLNSIG_WEIGHTS[next(iter(pathogenic or benign))]
    return CLNSIG_WEIGHTS["uncertain_significance"] if "uncertain_significance" in terms else None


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
        reasons.append(f"{annotated.af_field}=missing (+0)")
    elif af < 0.001:
        score += 20.0
        reasons.append(f"{annotated.af_field}<0.001 ({af!r}, +20)")
    elif af < 0.01:
        score += 12.0
        reasons.append(f"{annotated.af_field}<0.01 ({af!r}, +12)")
    elif af < 0.05:
        score += 5.0
        reasons.append(f"{annotated.af_field}<0.05 ({af!r}, +5)")

    if annotated.is_actionable_gene and (clnsig_pts is None or clnsig_pts >= 0):
        score += 10.0
        reasons.append(f"panel_gene={annotated.gene} (+10)")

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
