from __future__ import annotations

import math
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from typing import Literal

from .alleles import PLACEHOLDERS, AlleleView, decompose_multiallelic
from .models import KEY, GenotypeStatus, Variant

Failure = Literal["chrom", "pass", "qual", "genotype", "af", "no_alt"]


@dataclass(frozen=True, slots=True)
class FilterConfig:
    min_qual: float | None = None
    max_af: float | None = None
    af_field: str = "AF"
    pass_only: bool = False
    keep_missing_qual: bool = False
    keep_missing_af: bool = True
    exclude_hom_ref: bool = False
    chroms: frozenset[str] | None = None

    def __post_init__(self) -> None:
        if self.min_qual is not None and (not math.isfinite(self.min_qual) or self.min_qual < 0):
            raise ValueError("--min-qual must be finite and >= 0.")
        if self.max_af is not None and not 0 <= self.max_af <= 1:
            raise ValueError("--max-af must be between 0.0 and 1.0.")
        if not KEY.fullmatch(self.af_field):
            raise ValueError("--af-field must be a non-empty INFO key.")
        if isinstance(self.chroms, str):
            raise TypeError("chroms must be a collection of chromosome names, not a string")
        if self.chroms is not None:
            object.__setattr__(self, "chroms", frozenset(self.chroms))


@dataclass(slots=True)
class FilterStats:
    total: int = 0
    passed: int = 0
    failed_chrom: int = 0
    failed_pass: int = 0
    failed_qual: int = 0
    failed_genotype: int = 0
    failed_af: int = 0
    no_alt: int = 0
    gt_unavailable: int = 0
    af_field_seen: bool = False
    alleles_evaluated: int = 0
    alleles_passed: int = 0
    missing_af: int = 0
    unresolved_annotations: int = 0

    @property
    def filtered_out(self) -> int:
        return self.total - self.passed


def _eligible(v: Variant, c: FilterConfig, s: FilterStats) -> Iterator[AlleleView]:
    s.total += 1
    if c.chroms is not None and v.chrom not in c.chroms:
        s.failed_chrom += 1
        return
    if c.pass_only and not v.is_pass:
        s.failed_pass += 1
        return
    if c.min_qual is not None and (
        not c.keep_missing_qual if v.qual is None else v.qual < c.min_qual
    ):
        s.failed_qual += 1
        return
    if not v.alt or all(a in PLACEHOLDERS for a in v.alt):
        s.no_alt += 1
        return
    gt = v.genotypes() if c.exclude_hom_ref else None
    if gt and gt.status is GenotypeStatus.UNAVAILABLE:
        s.gt_unavailable += 1
    evaluated = passed = False
    for allele in decompose_multiallelic(v, c.af_field, genotypes=gt):
        if not evaluated:
            s.af_field_seen |= c.af_field in v.info
            evaluated = True
        s.alleles_evaluated += 1
        if allele.af is None:
            s.missing_af += 1
            if not c.keep_missing_af:
                continue
        elif c.max_af is not None and allele.af > c.max_af:
            continue
        if not passed:
            s.passed += 1
            passed = True
        s.alleles_passed += 1
        yield allele
    if not evaluated:
        s.failed_genotype += 1
    elif not passed:
        s.failed_af += 1


def evaluate_variant(variant: Variant, config: FilterConfig) -> Failure | None:
    """First site-level rejection reason, or None if at least one ALT passes."""
    s = FilterStats()
    if next(_eligible(variant, config, s), None) is not None:
        return None
    if s.failed_chrom:
        return "chrom"
    if s.failed_pass:
        return "pass"
    if s.failed_qual:
        return "qual"
    if s.no_alt:
        return "no_alt"
    return "genotype" if s.failed_genotype else "af"


def filter_variants(
    variants: Iterable[Variant], config: FilterConfig, stats: FilterStats | None = None
) -> Iterator[AlleleView]:
    """Stream one view per surviving ALT. Record and allele counters stay separate."""
    counts = stats or FilterStats()
    for variant in variants:
        yield from _eligible(variant, config, counts)
