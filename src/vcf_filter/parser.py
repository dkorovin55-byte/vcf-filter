from __future__ import annotations

import gzip
import io
import re
import warnings
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import BinaryIO, TextIO

from .models import FLOAT, KEY, FieldSpec, Variant, VCFHeader, VCFParseError, parse_info

__all__ = [
    "VCFParseError",
    "iter_variants",
    "parse_header",
    "parse_info",
    "parse_variant_line",
    "open_vcf_stream",
]
REQUIRED_COLUMNS = ("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
GZIP_MAGIC = b"\x1f\x8b"
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
_META_ITEM = re.compile(r'([A-Za-z_][\w.]*)=("(?:\\.|[^"\\])*"|[^,"]+)(?:,|$)')
_BASES = re.compile(r"[ACGTNacgtn]+")
_SEQ = _BASES.pattern
_MATE = r"(?:\[[^\s\[\]]+:[0-9]+\[|\][^\s\[\]]+:[0-9]+\])"
_ALT = re.compile(rf"(?:{_SEQ}|\*|<[^<>,\s]+>|\.{_SEQ}|{_SEQ}\.|{_SEQ}{_MATE}|{_MATE}{_SEQ})")


def _is_bgzf(raw: BinaryIO) -> bool:
    raw.seek(0)
    head = raw.read(12)
    if len(head) < 12 or not head[3] & 4:
        return False
    extra = raw.read(int.from_bytes(head[10:12], "little"))
    i = 0
    while i + 4 <= len(extra):
        size = int.from_bytes(extra[i + 2 : i + 4], "little")
        if extra[i : i + 2] == b"BC" and size == 2 and i + 6 <= len(extra):
            return True
        i += 4 + size
    return False


@contextmanager
def _open_vcf(path: str | Path, strict: bool) -> Iterator[TextIO]:
    with Path(path).open("rb") as raw:
        compressed = raw.read(2) == GZIP_MAGIC
        if compressed and _is_bgzf(raw):
            length = raw.seek(0, 2)
            raw.seek(max(0, length - len(BGZF_EOF)))
            if raw.read() != BGZF_EOF:
                msg = "Missing BGZF EOF marker (possible truncation)"
                if strict:
                    raise VCFParseError(msg)
                warnings.warn(msg, RuntimeWarning, stacklevel=2)
        raw.seek(0)
        with io.TextIOWrapper(
            gzip.GzipFile(fileobj=raw, mode="rb") if compressed else raw, encoding="utf-8"
        ) as text:
            yield text


def _field_spec(line: str, section: str) -> tuple[str, FieldSpec]:
    prefix = f"##{section}=<"
    if not line.startswith(prefix) or not line.endswith(">"):
        raise VCFParseError(f"Malformed ##{section} declaration")
    body = line[len(prefix) : -1]
    fields: dict[str, str] = {}
    offset = 0
    while offset < len(body):
        m = _META_ITEM.match(body, offset)
        if not m or m[1] in fields:
            raise VCFParseError(f"Malformed or duplicate ##{section} attribute")
        fields[m[1]] = m[2].strip('"')
        offset = m.end()
    key = fields.get("ID", "")
    number = fields.get("Number", "")
    kind = fields.get("Type", "")
    if (
        not KEY.fullmatch(key)
        or not re.fullmatch(r"(?:[0-9]{1,9}|[ARG.])", number)
        or kind not in ("Integer", "Float", "Flag", "Character", "String")
        or "Description" not in fields
        or (kind == "Flag") != (number == "0")
        or (
            section == "FORMAT"
            and (kind == "Flag" or (key == "GT" and (number, kind) != ("1", "String")))
        )
        or (section == "INFO" and key == "AF" and (number, kind) != ("A", "Float"))
    ):
        raise VCFParseError(f"Invalid ##{section} schema for {key!r}")
    columns: tuple[str, ...] = ()
    if section == "INFO" and key == "CSQ":
        desc = fields["Description"].partition("Format:")[2].strip(" '")
        columns = tuple(x.strip() for x in desc.split("|"))
        if (
            not desc
            or len(set(columns)) != len(columns)
            or not {"Allele", "ALLELE_NUM"}.intersection(columns)
        ):
            raise VCFParseError("Invalid CSQ Format in ##INFO")
    return key, FieldSpec(number, kind, columns)


def _read_header(lines: Iterator[tuple[int, str]]) -> VCFHeader:
    meta: list[str] = []
    schema: dict[str, FieldSpec] = {}
    formats: dict[str, FieldSpec] = {}
    version = ""
    reference = None
    for n, raw in lines:
        line = raw.rstrip("\r\n")
        if line.startswith("##"):
            if line.startswith("##fileformat="):
                version = line.partition("=")[2]
                if n != 1 or version not in ("VCFv4.2", "VCFv4.3"):
                    raise VCFParseError("Expected one initial ##fileformat=VCFv4.2 or VCFv4.3")
            elif line.startswith(("##INFO=", "##FORMAT=")):
                section = line[2 : line.index("=")]
                key, spec = _field_spec(line, section)
                target = schema if section == "INFO" else formats
                if key in target:
                    raise VCFParseError(f"Duplicate ##{section} declaration for {key}")
                target[key] = spec
            elif line.startswith("##reference="):
                reference = line.partition("=")[2]
            meta.append(line)
            continue
        if not line.startswith("#CHROM"):
            raise VCFParseError(f"Line {n}: data record encountered before #CHROM header line")
        cols = tuple(line.split("\t"))
        if (
            cols[:8] != REQUIRED_COLUMNS
            or len(cols) == 9
            or (len(cols) > 8 and cols[8] != "FORMAT")
        ):
            raise VCFParseError(f"Unexpected VCF header columns: {cols[:9]}")
        if not version:
            raise VCFParseError("Missing initial ##fileformat")
        samples = cols[9:]
        if len(samples) != len(set(samples)) or "" in samples:
            raise VCFParseError("Duplicate or empty sample ID")
        return VCFHeader(version, tuple(meta), cols, samples, schema, reference, formats)
    raise VCFParseError("Missing required #CHROM header line.")


def parse_variant_line(line: str, line_num: int = 0, *, header: VCFHeader | None = None) -> Variant:
    line = line.rstrip("\r\n")
    fields = line.split("\t", 9)
    if len(fields) < 8:
        raise VCFParseError(f"Line {line_num}: expected at least 8 tab-separated columns")
    if len(fields) == 9 or (
        header and header.columns and line.count("\t") + 1 != len(header.columns)
    ):
        raise VCFParseError(f"Line {line_num}: column count does not match header")
    if "\t\t" in line or line.startswith("\t") or line.endswith("\t"):
        raise VCFParseError(f"Line {line_num}: empty VCF field")
    chrom, pos, vid, ref, alts, qual, filters, info = fields[:8]
    if not pos.isascii() or not pos.isdecimal() or len(pos) > 10 or int(pos) > 2147483647:
        raise VCFParseError(f"Line {line_num}: invalid POS {pos!r}")
    alt = () if alts == "." else tuple(alts.split(","))
    if not _BASES.fullmatch(ref) or any(not _ALT.fullmatch(x) for x in alt):
        raise VCFParseError(f"Line {line_num}: invalid REF or ALT")
    if (len(alt) > 1 and len(alt) != len(set(alt))) or chrom == "." or any(map(str.isspace, chrom)):
        raise VCFParseError(f"Line {line_num}: invalid CHROM or duplicate ALT")
    q = None
    if qual != ".":
        if not FLOAT.fullmatch(qual) or not 0 <= (q := float(qual)) < float("inf"):
            raise VCFParseError(
                f"Line {line_num}: invalid QUAL (expected finite non-negative number)"
            )
    fmt = fields[8] if len(fields) > 8 else None
    if fmt:
        keys = fmt.split(":")
        if "GT" in keys[1:] or "" in keys or len(keys) != len(set(keys)):
            raise VCFParseError(f"Line {line_num}: invalid FORMAT or GT not first")
    return Variant(
        chrom,
        int(pos),
        None if vid == "." else vid,
        ref,
        alt,
        q,
        () if filters == "." else tuple(filters.split(";")),
        info,
        fmt,
        fields[9] if fmt else "",
        header or VCFHeader(),
        line_num,
    )


def _validate_value(v: Variant, name: str, value: str | bool, spec: FieldSpec) -> None:
    if (value is True) != (spec.kind == "Flag"):
        raise v.error(f"Incompatible type for {name}")
    if not isinstance(value, str) or value == ".":
        return
    parts = value.split(",")
    size = {"A": len(v.alt), "R": len(v.alt) + 1}.get(spec.number)
    if spec.number.isdecimal():
        size = int(spec.number)
    if "" in parts or (size is not None and len(parts) != size):
        raise v.error(f"Invalid cardinality for {name}")
    for token in parts:
        if token == ".":
            continue
        if (
            (spec.kind == "Integer" and not re.fullmatch(r"[+-]?[0-9]+", token))
            or (spec.kind == "Float" and not FLOAT.fullmatch(token))
            or (spec.kind == "Character" and len(v.text(token)) != 1)
        ):
            raise v.error(f"Invalid {spec.kind} for {name}")


def _validate_record(v: Variant, af_field: str) -> None:
    for name, value in v.info.items():
        spec = v.header.schema.get(name)
        if spec:
            _validate_value(v, name, value, spec)
    if v.format_str:
        keys = v.format_str.split(":")
        for sample in re.finditer(r"[^\t]+", v.raw_samples):
            values = sample[0].split(":")
            if len(values) > len(keys) or "" in values:
                raise v.error("Invalid sample field count")
            for key, token in zip(keys, values, strict=False):
                spec = v.header.formats.get(key)
                if spec:
                    _validate_value(v, key, token, spec)
    v.genotypes()
    if af_field != "AF":
        v.get_af_values()
    v.get_af_values(af_field)


@contextmanager
def open_vcf_stream(
    path: str | Path, *, strict: bool = False, af_field: str = "AF"
) -> Iterator[tuple[VCFHeader, Iterator[Variant]]]:
    """Parse the header once and consume the remaining rows within the context."""
    with _open_vcf(path, strict) as handle:
        lines = enumerate(handle, 1)
        header = _read_header(lines)

        def records() -> Iterator[Variant]:
            for n, line in lines:
                if line.startswith("#"):
                    raise VCFParseError(f"Line {n}: repeated header or metadata after #CHROM")
                item = parse_variant_line(line, n, header=header)
                if strict:
                    _validate_record(item, af_field)
                yield item

        yield header, records()


def parse_header(path: str | Path) -> VCFHeader:
    with open_vcf_stream(path) as (header, _):
        return header


def iter_variants(
    path: str | Path, *, strict: bool = False, af_field: str = "AF"
) -> Iterator[Variant]:
    with open_vcf_stream(path, strict=strict, af_field=af_field) as (_, rows):
        yield from rows
