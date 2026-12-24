from __future__ import annotations

import gzip
import math
from collections.abc import Iterator
from pathlib import Path
from typing import TextIO

from vcf_filter.models import Variant, VCFHeader, VCFParseError, parse_info

REQUIRED_COLUMNS = ("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
GZIP_MAGIC = b"\x1f\x8b"

__all__ = [
    "REQUIRED_COLUMNS",
    "VCFParseError",
    "iter_variants",
    "parse_header",
    "parse_info",
    "parse_variant_line",
]


def _is_gzip_file(path: Path) -> bool:
    with path.open("rb") as raw:
        return raw.read(2) == GZIP_MAGIC


def _open_vcf(path: str | Path) -> TextIO:
    file_path = Path(path)
    if _is_gzip_file(file_path):
        return gzip.open(file_path, mode="rt", encoding="utf-8")
    return file_path.open(mode="r", encoding="utf-8")


def _validate_header_columns(columns: tuple[str, ...]) -> None:
    if len(columns) < 8 or columns[:8] != REQUIRED_COLUMNS:
        raise VCFParseError(f"Unexpected VCF header columns: {columns[:8]}")
    if len(columns) >= 9 and columns[8] != "FORMAT":
        raise VCFParseError(f"Column 9 must be 'FORMAT', got '{columns[8]}'.")


def parse_variant_line(line: str, line_num: int = 0) -> Variant:
    """Parse a single tab-delimited VCF data line into a Variant object."""
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) < 8:
        raise VCFParseError(
            f"Line {line_num}: expected at least 8 tab-separated columns, got {len(fields)}."
        )

    chrom, pos_raw, id_raw, ref, alt_raw, qual_raw, filter_raw, info_raw = fields[:8]

    try:
        pos = int(pos_raw)
        if pos < 0:
            raise ValueError
    except ValueError as exc:
        raise VCFParseError(f"Line {line_num}: invalid POS value '{pos_raw}'.") from exc

    variant_id = None if id_raw == "." else id_raw
    alt = () if alt_raw == "." else tuple(alt_raw.split(","))

    if qual_raw == ".":
        qual = None
    else:
        try:
            qual = float(qual_raw)
        except ValueError as exc:
            raise VCFParseError(f"Line {line_num}: invalid QUAL value '{qual_raw}'.") from exc
        if not math.isfinite(qual) or qual < 0.0:
            raise VCFParseError(
                f"Line {line_num}: QUAL must be a finite non-negative number, got '{qual_raw}'."
            )

    filter_status = () if filter_raw == "." else tuple(filter_raw.split(";"))
    format_str = fields[8] if len(fields) >= 9 and fields[8] != "." else None
    samples = tuple(fields[9:]) if len(fields) >= 10 else ()

    return Variant(
        chrom=chrom,
        pos=pos,
        variant_id=variant_id,
        ref=ref,
        alt=alt,
        qual=qual,
        filter_status=filter_status,
        raw_info=info_raw,
        format_str=format_str,
        samples=samples,
    )


def parse_header(path: str | Path) -> VCFHeader:
    """Read only the header section of a VCF file without scanning data lines."""
    fileformat: str | None = None
    meta_lines: list[str] = []
    columns: tuple[str, ...] = ()

    with _open_vcf(path) as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if line.startswith("##"):
                meta_lines.append(line)
                if line.startswith("##fileformat="):
                    fileformat = line.split("=", 1)[1]
            elif line.startswith("#CHROM"):
                columns = tuple(line.split("\t"))
                break
            elif line:
                raise VCFParseError("Data record encountered before #CHROM header line.")

    if not columns:
        raise VCFParseError("Missing required #CHROM header line.")

    _validate_header_columns(columns)

    samples = columns[9:] if len(columns) > 9 else ()
    return VCFHeader(
        fileformat=fileformat,
        meta_lines=tuple(meta_lines),
        columns=columns,
        samples=samples,
    )


def iter_variants(path: str | Path) -> Iterator[Variant]:
    """Stream Variant objects one by one from a .vcf, .vcf.gz, or .vcf.bgz file."""
    header_seen = False

    with _open_vcf(path) as handle:
        for line_num, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                columns = tuple(line.split("\t"))
                _validate_header_columns(columns)
                header_seen = True
                continue
            if not header_seen:
                raise VCFParseError(
                    f"Line {line_num}: data record encountered before #CHROM header line."
                )
            yield parse_variant_line(line, line_num=line_num)

    if not header_seen:
        raise VCFParseError("Missing required #CHROM header line.")