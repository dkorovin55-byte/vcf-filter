from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

from vcf_filter.models import Variant


@dataclass(frozen=True, slots=True)
class FilterConfig:
    """Configurable thresholds and rules for streaming variant filtering."""

    min_qual: float | None = None
    max_af: float | None = None
    af_field: str = "AF"
    pass_only: bool = False
    keep_missing_qual: bool = False
    keep_missing_af: bool = True
    exclude_hom_ref: bool = False
    chroms: frozenset[str] | None = None

    def __post_init__(self) -> None:
        if self.chroms is not None and not isinstance(self.chroms, frozenset):
            object.__setattr__(self, "chroms", frozenset(self.chroms))


@dataclass(slots=True)
class FilterStats:
    """Tracks streaming filter counts without storing variants in memory."""

    total: int = 0
    passed: int = 0
    failed_chrom: int = 0
    failed_pass: int = 0
    failed_qual: int = 0
    failed_genotype: int = 0
    failed_af: int = 0

    @property
    def filtered_out(self) -> int:
        return self.total - self.passed


def evaluate_variant(variant: Variant, config: FilterConfig) -> str | None:
    """Return None if variant passes all filters, or the first failure reason.

    Checks cheap non-INFO fields first so filtered records never trigger lazy INFO parsing.
    """
    if config.chroms is not None and variant.chrom not in config.chroms:
        return "chrom"

    if config.pass_only and not variant.is_pass:
        return "pass"

    if config.min_qual is not None:
        if variant.qual is None:
            if not config.keep_missing_qual:
                return "qual"
        elif variant.qual < config.min_qual:
            return "qual"

    if config.exclude_hom_ref and variant.has_non_ref_genotype() is False:
        return "genotype"

    if config.max_af is not None:
        af = variant.get_min_af(config.af_field)
        if af is None:
            if not config.keep_missing_af:
                return "af"
        elif af > config.max_af:
            return "af"

    return None


def filter_variants(
    variants: Iterable[Variant],
    config: FilterConfig,
    stats: FilterStats | None = None,
) -> Iterator[Variant]:
    """Stream only variants that satisfy FilterConfig, updating FilterStats if provided."""
    for variant in variants:
        if stats is not None:
            stats.total += 1

        reason = evaluate_variant(variant, config)
        if reason is None:
            if stats is not None:
                stats.passed += 1
            yield variant
        elif stats is not None:
            if reason == "chrom":
                stats.failed_chrom += 1
            elif reason == "pass":
                stats.failed_pass += 1
            elif reason == "qual":
                stats.failed_qual += 1
            elif reason == "genotype":
                stats.failed_genotype += 1
            elif reason == "af":
                stats.failed_af += 1