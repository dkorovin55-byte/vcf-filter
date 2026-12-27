"""ALT-indexed views. No VCF rewriting or remapping of genotype likelihoods."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

from .models import Genotypes, GenotypeStatus, Variant

PLACEHOLDERS = frozenset({"<NON_REF>", "<*>"})


@dataclass(frozen=True, slots=True)
class AlleleView:
    variant: Variant
    alt_index: int
    alt: str
    af: float | None
    af_field: str
    genotype_status: GenotypeStatus | None

    def value(self, key: str) -> str | None:
        """Return encoded annotation only when its assignment is unambiguous."""
        v = self.variant
        raw = v.info.get(key)
        if not isinstance(raw, str) or raw == ".":
            return None
        spec = v.header.schema.get(key)
        if spec and spec.number in ("A", "R"):
            values = v.annotation_slots(key)
            offset = int(spec.number == "R")
            if len(values) != len(v.alt) + offset:
                raise v.error(f"Invalid {key} cardinality")
            value = values[self.alt_index - 1 + offset]
            return None if value == "." else value
        # ALTs are unique. More than two placeholders cannot occur.
        if v.is_multiallelic and (
            len(v.alt) > len(PLACEHOLDERS) + 1 or sum(x not in PLACEHOLDERS for x in v.alt) != 1
        ):
            return None
        return raw


def decompose_multiallelic(
    v: Variant, af_field: str = "AF", *, genotypes: Genotypes | None = None
) -> Iterator[AlleleView]:
    """Yield eligible ALTs in input order. GT indices are one-based."""
    if genotypes and genotypes.status not in (GenotypeStatus.ALT, GenotypeStatus.UNAVAILABLE):
        return
    frequencies: tuple[float | None, ...] | None = None
    for i, alt in enumerate(v.alt, 1):
        if alt in PLACEHOLDERS:
            continue
        if genotypes and genotypes.status is GenotypeStatus.ALT and i not in genotypes.called_alts:
            continue
        if frequencies is None:
            frequencies = v.get_af_values(af_field)
        yield AlleleView(
            v,
            i,
            alt,
            frequencies[i - 1] if frequencies else None,
            af_field,
            genotypes.status if genotypes else None,
        )
