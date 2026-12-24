from __future__ import annotations

import math
from dataclasses import dataclass, field


class VCFParseError(ValueError):
    """Raised when a VCF file or record violates the expected format."""


def parse_info(raw_info: str) -> dict[str, str | bool]:
    """Parse VCF INFO column into a dictionary (flags map to True)."""
    if not raw_info or raw_info == ".":
        return {}

    parsed: dict[str, str | bool] = {}
    for entry in raw_info.split(";"):
        if not entry:
            continue
        if "=" in entry:
            key, value = entry.split("=", 1)
            parsed[key] = value
        else:
            parsed[entry] = True
    return parsed


@dataclass(frozen=True, slots=True)
class VCFHeader:
    """Metadata and column header extracted from a VCF file."""

    fileformat: str | None = None
    meta_lines: tuple[str, ...] = ()
    columns: tuple[str, ...] = ()
    samples: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class Variant:
    """Single genomic variant record with lazy INFO parsing."""

    chrom: str
    pos: int
    variant_id: str | None
    ref: str
    alt: tuple[str, ...]
    qual: float | None
    filter_status: tuple[str, ...]
    raw_info: str = ""
    format_str: str | None = None
    samples: tuple[str, ...] = ()
    _info_cache: dict[str, str | bool] | None = field(
        default=None, init=False, repr=False, compare=False
    )

    @property
    def info(self) -> dict[str, str | bool]:
        """Lazily parse and cache the INFO column on first access."""
        cached = self._info_cache
        if cached is None:
            cached = parse_info(self.raw_info)
            object.__setattr__(self, "_info_cache", cached)
        return cached

    @property
    def is_pass(self) -> bool:
        return self.filter_status == ("PASS",)

    @property
    def is_multiallelic(self) -> bool:
        return len(self.alt) > 1

    def get_af_values(self, af_field: str = "AF") -> tuple[float, ...]:
        """Extract validated [0.0, 1.0] allele frequencies from INFO[af_field]."""
        raw_af = self.info.get(af_field)
        if not isinstance(raw_af, str) or raw_af == ".":
            return ()

        values: list[float] = []
        for token in raw_af.split(","):
            token = token.strip()
            if not token or token == ".":
                continue
            try:
                val = float(token)
            except ValueError as exc:
                raise VCFParseError(
                    f"Invalid {af_field} value '{token}' at {self.chrom}:{self.pos}."
                ) from exc
            if not math.isfinite(val) or not (0.0 <= val <= 1.0):
                raise VCFParseError(
                    f"Out-of-range or non-finite {af_field} value '{token}' at {self.chrom}:{self.pos}."
                )
            values.append(val)
        return tuple(values)

    def get_min_af(self, af_field: str = "AF") -> float | None:
        """Return the minimum allele frequency across ALT alleles for af_field."""
        afs = self.get_af_values(af_field)
        return min(afs) if afs else None

    @property
    def af_values(self) -> tuple[float, ...]:
        return self.get_af_values("AF")

    @property
    def min_af(self) -> float | None:
        return self.get_min_af("AF")

    @property
    def gene(self) -> str | None:
        val = self.info.get("GENE")
        return val if isinstance(val, str) and val != "." else None

    def has_non_ref_genotype(self) -> bool | None:
        """Return True if any sample carries an ALT allele, False if all are 0/0 or ./., or None if no samples exist."""
        if not self.format_str or not self.samples:
            return None

        format_keys = self.format_str.split(":")
        try:
            gt_idx = format_keys.index("GT")
        except ValueError:
            return None

        for sample in self.samples:
            parts = sample.split(":")
            if gt_idx >= len(parts):
                continue
            gt = parts[gt_idx]
            for allele in gt.replace("|", "/").split("/"):
                if allele and allele not in ("0", "."):
                    return True
        return False