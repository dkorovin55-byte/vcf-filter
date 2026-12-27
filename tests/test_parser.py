import gzip
from pathlib import Path
from types import GeneratorType

import pytest

from vcf_filter.parser import (
    VCFParseError,
    iter_variants,
    parse_header,
    parse_info,
    parse_variant_line,
)

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_parse_header() -> None:
    header = parse_header(SAMPLE_VCF)
    assert header.fileformat == "VCFv4.2"
    assert len(header.columns) == 8
    assert header.samples == ()
    assert len(header.meta_lines) == 9


def test_iter_variants_is_streaming_generator() -> None:
    stream = iter_variants(SAMPLE_VCF)
    assert isinstance(stream, GeneratorType)
    variants = list(stream)
    assert len(variants) == 9


def test_parse_standard_variant_and_lazy_info() -> None:
    variants = list(iter_variants(SAMPLE_VCF))
    brca1 = variants[1]

    # INFO is not parsed until accessed
    assert brca1._info_cache is None

    assert brca1.chrom == "chr17"
    assert brca1.pos == 43094464
    assert brca1.variant_id == "rs80357906"
    assert brca1.ref == "G"
    assert brca1.alt == ("A",)
    assert brca1.qual == 99.5
    assert brca1.is_pass is True
    assert brca1.info["DB"] is True
    assert brca1._info_cache is not None
    assert brca1.gene == "BRCA1"
    assert brca1.af_values == (0.0001,)


def test_parse_multiallelic_and_missing_id() -> None:
    variants = list(iter_variants(SAMPLE_VCF))
    pcsk9 = variants[4]

    assert pcsk9.gene == "PCSK9,PCSK9"
    assert pcsk9.variant_id is None
    assert pcsk9.alt == ("A", "T")
    assert pcsk9.is_multiallelic is True
    assert pcsk9.af_values == (0.002, 0.18)
    assert pcsk9.min_af == 0.002


def test_parse_missing_qual_af_and_filter() -> None:
    variants = list(iter_variants(SAMPLE_VCF))
    hbb = variants[6]
    apoe = variants[7]
    mecp2 = variants[8]

    assert hbb.qual is None
    assert apoe.af_values == ()
    assert apoe.min_af is None
    assert mecp2.filter_status == ()
    assert mecp2.is_pass is False


def test_gzip_detected_even_with_bgz_suffix(tmp_path: Path) -> None:
    raw_bytes = SAMPLE_VCF.read_bytes()
    for filename in ("sample.vcf.gz", "sample.vcf.bgz"):
        compressed = tmp_path / filename
        with gzip.open(compressed, "wb") as handle:
            handle.write(raw_bytes)

        header = parse_header(compressed)
        variants = list(iter_variants(compressed))
        assert header.fileformat == "VCFv4.2"
        assert len(variants) == 9
        assert variants[1].gene == "BRCA1"


def test_parse_info_empty_and_dot() -> None:
    assert parse_info(".") == {}
    assert parse_info("") == {}
    assert parse_info("DP=42;DB") == {"DP": "42", "DB": True}


def test_parse_variant_line_errors_and_nan_protection() -> None:
    with pytest.raises(VCFParseError, match="at least 8"):
        parse_variant_line("chr1\t100\t.\tA\tG", line_num=1)

    with pytest.raises(VCFParseError, match="invalid POS"):
        parse_variant_line("chr1\tabc\t.\tA\tG\t50\tPASS\t.", line_num=2)

    with pytest.raises(VCFParseError, match="invalid POS"):
        parse_variant_line("chr1\t-5\t.\tA\tG\t50\tPASS\t.", line_num=3)

    with pytest.raises(VCFParseError, match="invalid QUAL"):
        parse_variant_line("chr1\t100\t.\tA\tG\tnot_a_float\tPASS\t.", line_num=4)

    for bad_qual in ("NaN", "inf", "-inf", "-10.0"):
        with pytest.raises(VCFParseError, match="finite non-negative"):
            parse_variant_line(f"chr1\t100\t.\tA\tG\t{bad_qual}\tPASS\t.", line_num=5)

    for bad_af in ("NaN", "inf", "-0.01", "1.2"):
        variant = parse_variant_line(f"chr1\t100\t.\tA\tG\t50\tPASS\tAF={bad_af}", line_num=6)
        with pytest.raises(VCFParseError, match="Out-of-range or non-finite AF"):
            _ = variant.min_af


def test_parse_custom_af_field_and_telomeric_pos_zero() -> None:
    variant = parse_variant_line("chr1\t0\t.\tN\t<DEL>\t50\tPASS\tgnomAD_AF=0.0003", line_num=1)
    assert variant.pos == 0
    assert variant.min_af is None
    assert variant.get_min_af("gnomAD_AF") == 0.0003


def test_parse_sample_genotypes() -> None:
    no_samples = parse_variant_line("chr1\t100\t.\tA\tG\t50\tPASS\t.", line_num=1)
    assert no_samples.has_non_ref_genotype() is None

    hom_ref = parse_variant_line(
        "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/0:40\t./.:0", line_num=2
    )
    assert hom_ref.has_non_ref_genotype() is False

    het = parse_variant_line("chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/0:40\t0|1:35", line_num=3)
    assert het.has_non_ref_genotype() is True


def test_empty_file_and_malformed_header_in_stream(tmp_path: Path) -> None:
    empty_vcf = tmp_path / "empty.vcf"
    empty_vcf.write_text("", encoding="utf-8")
    with pytest.raises(VCFParseError, match="Missing required #CHROM"):
        list(iter_variants(empty_vcf))

    bad_header = tmp_path / "bad_header.vcf"
    bad_header.write_text("#CHROM\tPOS\tREF\nchr1\t100\tA\n", encoding="utf-8")
    with pytest.raises(VCFParseError, match="Unexpected VCF header columns"):
        list(iter_variants(bad_header))

    header_only = tmp_path / "header_only.vcf"
    header_only.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        encoding="utf-8",
    )
    assert list(iter_variants(header_only)) == []


@pytest.mark.parametrize("alt", ["A]1:5]G", "A[1:5[G", "]1:5]", "[1:5[", "A[1:5]"])
def test_invalid_breakend(alt: str) -> None:
    with pytest.raises(VCFParseError, match="invalid REF or ALT"):
        parse_variant_line(f"1\t10\t.\tA\t{alt}\t60\tPASS\t.")


@pytest.mark.parametrize("alt", ["A]1:5]", "]1:5]G", "A[1:5[", "[1:5[G", "A.", ".G"])
def test_breakend_orientation(alt: str) -> None:
    assert parse_variant_line(f"1\t10\t.\tA\t{alt}\t60\tPASS\t.").alt == (alt,)
