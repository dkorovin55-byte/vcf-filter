from __future__ import annotations

import math
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from enum import Enum
from types import MappingProxyType


class VCFParseError(ValueError):
    """Invalid data in the supported VCF profile."""


FLOAT = re.compile(r"[+-]?(?:[0-9]*\.)?[0-9]+(?:[Ee][+-]?[0-9]+)?")
KEY = re.compile(r"(?:[A-Za-z_][A-Za-z0-9_.]*|1000G)")
_ESCAPED = re.compile(r"%(?:3A|3B|3D|25|2C|0D|0A|09)")


def decode_value(value: str) -> str:
    """Decode only VCF reserved escapes, once, after tokenization."""
    return _ESCAPED.sub(lambda m: chr(int(m[0][1:], 16)), value)


def parse_info(raw_info: str) -> dict[str, str | bool]:
    """Return raw encoded values. Nested delimiters belong to the field parser."""
    parsed: dict[str, str | bool] = {}
    if raw_info in ("", "."):
        return parsed
    for entry in raw_info.split(";"):
        key, sep, value = entry.partition("=")
        if not KEY.fullmatch(key) or (sep and (not value or "=" in value)):
            raise VCFParseError(f"Invalid INFO entry {entry!r}")
        if key in parsed:
            raise VCFParseError(f"Duplicate INFO key {key}")
        parsed[key] = value if sep else True
    return parsed


@dataclass(frozen=True, slots=True)
class FieldSpec:
    number: str
    kind: str
    fields: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class VCFHeader:
    fileformat: str = "VCFv4.3"
    meta_lines: tuple[str, ...] = ()
    columns: tuple[str, ...] = ()
    samples: tuple[str, ...] = ()
    schema: Mapping[str, FieldSpec] = field(default_factory=dict, hash=False)
    reference: str | None = None
    formats: Mapping[str, FieldSpec] = field(default_factory=dict, hash=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "schema", MappingProxyType(dict(self.schema)))
        object.__setattr__(self, "formats", MappingProxyType(dict(self.formats)))


class GenotypeStatus(str, Enum):
    UNAVAILABLE = "no_gt"
    NO_CALL = "no_call"
    PARTIAL = "partial"
    HOM_REF = "hom_ref"
    ALT = "alt_present"


@dataclass(frozen=True, slots=True)
class Genotypes:
    status: GenotypeStatus
    called_alts: frozenset[int] = frozenset()


_GT_SEP = re.compile(r"[/|]")
_GT = re.compile(r"\t([^\t:]*)")
# Fast path for runs of complete diploid reference calls, without splitting samples.
_NON_REF = re.compile(r"\t(?!0[/|]0(?:\t|$))([^\t]*)")


@dataclass(frozen=True, slots=True)
class Variant:
    chrom: str
    pos: int
    variant_id: str | None
    ref: str
    alt: tuple[str, ...]
    qual: float | None
    filter_status: tuple[str, ...]
    raw_info: str = "."
    format_str: str | None = None
    raw_samples: str = field(default="", repr=False)
    header: VCFHeader = field(default_factory=VCFHeader, repr=False, compare=False)
    line_num: int = field(default=0, compare=False)
    _info_cache: Mapping[str, str | bool] | None = field(
        default=None, init=False, repr=False, compare=False
    )
    _af_cache: tuple[str, tuple[float | None, ...]] | None = field(
        default=None, init=False, repr=False, compare=False
    )
    _gt_cache: Genotypes | None = field(default=None, init=False, repr=False, compare=False)

    _slots: Mapping[str, tuple[str, ...]] | None = field(
        default=None, init=False, repr=False, compare=False
    )

    def annotation_slots(self, key: str) -> tuple[str, ...]:
        if self._slots is not None and key in self._slots:
            return self._slots[key]
        raw = self.info[key]
        if not isinstance(raw, str):
            raise self.error(f"Expected values for {key}")
        values = tuple(raw.split(","))
        if "" in values:
            raise self.error(f"Invalid {key} cardinality")
        object.__setattr__(self, "_slots", MappingProxyType({**(self._slots or {}), key: values}))
        return values

    def error(self, message: str) -> VCFParseError:
        return VCFParseError(f"Line {self.line_num} ({self.chrom}:{self.pos}): {message}")

    @property
    def info(self) -> Mapping[str, str | bool]:
        cached = self._info_cache
        if cached is None:
            try:
                cached = MappingProxyType(parse_info(self.raw_info))
            except VCFParseError as exc:
                raise self.error(str(exc)) from exc
            object.__setattr__(self, "_info_cache", cached)
        return cached

    @property
    def samples(self) -> tuple[str, ...]:
        return tuple(self.raw_samples.split("\t")) if self.raw_samples else ()

    @property
    def is_pass(self) -> bool:
        return self.filter_status == ("PASS",)

    @property
    def is_multiallelic(self) -> bool:
        return len(self.alt) > 1

    def text(self, raw: str) -> str:
        return decode_value(raw) if self.header.fileformat == "VCFv4.3" else raw

    def get_af_values(self, af_field: str = "AF") -> tuple[float | None, ...]:
        """Preserve missing slots. A wholly absent value has no slots."""
        if self._af_cache is not None and self._af_cache[0] == af_field:
            return self._af_cache[1]
        raw = self.info.get(af_field)
        values: list[float | None] = []
        if raw is not None and raw != ".":
            if not isinstance(raw, str):
                raise self.error(f"{af_field} cannot be a flag")
            spec = self.header.schema.get(af_field)
            if spec and (
                spec.kind not in ("Float", "Integer") or spec.number not in ("A", "1", ".")
            ):
                raise self.error(f"Incompatible declaration for {af_field}")
            parts = raw.split(",")
            if len(parts) != len(self.alt) or (spec and spec.number == "1" and len(parts) != 1):
                raise self.error(f"{af_field} must have one value per ALT")
            for token in parts:
                if token == ".":
                    values.append(None)
                    continue
                if (
                    not FLOAT.fullmatch(token)
                    or not math.isfinite(val := float(token))
                    or not 0 <= val <= 1
                    or (
                        val == 0
                        and token.startswith("-")
                        and any(c in "123456789" for c in re.split("[Ee]", token)[0])
                    )
                ):
                    raise self.error(f"Out-of-range or non-finite {af_field} value {token!r}")
                values.append(val or 0.0)
        result = tuple(values)
        object.__setattr__(self, "_af_cache", (af_field, result))
        return result

    def get_min_af(self, af_field: str = "AF") -> float | None:
        return min((x for x in self.get_af_values(af_field) if x is not None), default=None)

    @property
    def af_values(self) -> tuple[float | None, ...]:
        return self.get_af_values()

    @property
    def min_af(self) -> float | None:
        return self.get_min_af()

    @property
    def gene(self) -> str | None:
        val = self.info.get("GENE")
        return self.text(val) if isinstance(val, str) and val != "." else None

    def genotypes(self) -> Genotypes:
        if self._gt_cache is None:
            object.__setattr__(self, "_gt_cache", self._scan_gt())
        assert self._gt_cache is not None
        return self._gt_cache

    def _scan_gt(self) -> Genotypes:
        if not self.raw_samples or not self.format_str or self.format_str.split(":", 1)[0] != "GT":
            return Genotypes(GenotypeStatus.UNAVAILABLE)
        called: set[int] = set()
        missing = False
        ref = False
        only_gt = self.format_str == "GT"
        pattern = _NON_REF if only_gt else _GT
        # A leading delimiter lets the regex engine use a literal prefix search.
        samples = "\t" + self.raw_samples
        end = 0
        for match in pattern.finditer(samples):
            if only_gt and match.start() > end:
                ref = True
            end = match.end()
            gt = match[1]
            if gt in ("0/0", "0|0"):
                ref = True
                continue
            for piece in _GT_SEP.split(gt):
                if piece == ".":
                    missing = True
                elif piece == "0":
                    ref = True
                elif (
                    piece.isascii()
                    and piece.isdecimal()
                    and not piece.startswith("0")
                    and len(piece) <= 10
                    and 1 <= int(piece) <= len(self.alt)
                ):
                    called.add(int(piece))
                else:
                    raise self.error(f"Invalid GT {gt!r} for {len(self.alt)} ALT alleles")
        ref |= only_gt and end < len(samples)
        if called:
            return Genotypes(GenotypeStatus.ALT, frozenset(called))
        if missing:
            return Genotypes(GenotypeStatus.PARTIAL if ref else GenotypeStatus.NO_CALL)
        return Genotypes(GenotypeStatus.HOM_REF)

    def has_non_ref_genotype(self) -> bool | None:
        gt = self.genotypes()
        return None if gt.status is GenotypeStatus.UNAVAILABLE else bool(gt.called_alts)
