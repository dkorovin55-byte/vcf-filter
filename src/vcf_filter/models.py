from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True, slots=True)
class VCFHeader:
    """Metadata and column header extracted from a VCF file."""

    fileformat: str | None = None
    meta_lines: tuple[str, ...] = ()
    columns: tuple[str, ...] = ()
    samples: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class Variant:
    """Single genomic variant record from a VCF file."""

    chrom: str
    pos: int
    variant_id: str | None
    ref: str
    alt: tuple[str, ...]
    qual: float | None
    filter_status: tuple[str, ...]
    info: dict[str, str | bool] = field(default_factory=dict)

    @property
    def is_pass(self) -> bool:
        return self.filter_status == ("PASS",)

    @property
    def is_multiallelic(self) -> bool:
        return len(self.alt) > 1

    @property
    def af_values(self) -> tuple[float, ...]:
        """Extract numeric allele frequencies from INFO['AF'] if present."""
        raw_af = self.info.get("AF")
        if not isinstance(raw_af, str) or raw_af == ".":
            return ()

        values: list[float] = []
        for token in raw_af.split(","):
            token = token.strip()
            if token and token != ".":
                try:
                    values.append(float(token))
                except ValueError:
                    continue
        return tuple(values)

    @property
    def min_af(self) -> float | None:
        """Return the minimum allele frequency across ALT alleles, or None."""
        afs = self.af_values
        return min(afs) if afs else None

    @property
    def gene(self) -> str | None:
        val = self.info.get("GENE")
        return val if isinstance(val, str) and val != "." else None