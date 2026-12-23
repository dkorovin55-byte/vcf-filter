from __future__ import annotations

import gzip
from collections.abc import Iterator
from pathlib import Path
from typing import TextIO

from vcf_filter.models import Variant, VCFHeader

REQUIRED_COLUMNS = ("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")


class VCFParseError(ValueError):
    """Raised when a VCF file or record violates the expected format."""


def _open_vcf(path: str | Path) -> TextIO:
    file_path = Path(path)
    if file_path.suffix == ".gz":
        return gzip.open(file_path, mode="rt", encoding="utf-8")
    return file_path.open(mode="r", encoding="utf-8")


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
        if pos <= 0:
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

    filter_status = () if filter_raw == "." else tuple(filter_raw.split(";"))
    info = parse_info(info_raw)

    return Variant(
        chrom=chrom,
        pos=pos,
        variant_id=variant_id,
        ref=ref,
        alt=alt,
        qual=qual,
        filter_status=filter_status,
        info=info,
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

    if columns[:8] != REQUIRED_COLUMNS:
        raise VCFParseError(f"Unexpected VCF header columns: {columns[:8]}")

    samples = columns[9:] if len(columns) > 9 else ()
    return VCFHeader(
        fileformat=fileformat,
        meta_lines=tuple(meta_lines),
        columns=columns,
        samples=samples,
    )


def iter_variants(path: str | Path) -> Iterator[Variant]:
    """Stream Variant objects one by one from a .vcf or .vcf.gz file."""
    header_seen = False

    with _open_vcf(path) as handle:
        for line_num, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header_seen = True
                continue
            if not header_seen:
                raise VCFParseError(
                    f"Line {line_num}: data record encountered before #CHROM header line."
                )
            yield parse_variant_line(line, line_num=line_num)