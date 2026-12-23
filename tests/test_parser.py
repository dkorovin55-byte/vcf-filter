from pathlib import Path
from types import GeneratorType

import pytest

from vcf_filter.parser import VCFParseError, iter_variants, parse_header, parse_info, parse_variant_line

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_parse_header():
    header = parse_header(SAMPLE_VCF)
    assert header.fileformat == "VCFv4.2"
    assert len(header.columns) == 8
    assert header.samples == ()
    assert len(header.meta_lines) == 9


def test_iter_variants_is_streaming_generator():
    stream = iter_variants(SAMPLE_VCF)
    assert isinstance(stream, GeneratorType)
    variants = list(stream)
    assert len(variants) == 9


def test_parse_standard_variant_and_info_flag():
    variants = list(iter_variants(SAMPLE_VCF))
    brca1 = variants[0]

    assert brca1.chrom == "chr17"
    assert brca1.pos == 43094464
    assert brca1.variant_id == "rs80357906"
    assert brca1.ref == "G"
    assert brca1.alt == ("A",)
    assert brca1.qual == 99.5
    assert brca1.is_pass is True
    assert brca1.info["DB"] is True
    assert brca1.gene == "BRCA1"
    assert brca1.af_values == (0.0001,)


def test_parse_multiallelic_and_missing_id():
    variants = list(iter_variants(SAMPLE_VCF))
    pcsk9 = variants[4]

    assert pcsk9.gene == "PCSK9"
    assert pcsk9.variant_id is None
    assert pcsk9.alt == ("A", "T")
    assert pcsk9.is_multiallelic is True
    assert pcsk9.af_values == (0.002, 0.18)
    assert pcsk9.min_af == 0.002


def test_parse_missing_qual_af_and_filter():
    variants = list(iter_variants(SAMPLE_VCF))
    hbb = variants[6]
    apoe = variants[7]
    mecp2 = variants[8]

    assert hbb.qual is None
    assert apoe.af_values == ()
    assert apoe.min_af is None
    assert mecp2.filter_status == ()
    assert mecp2.is_pass is False


def test_parse_info_empty_and_dot():
    assert parse_info(".") == {}
    assert parse_info("") == {}
    assert parse_info("DP=42;DB") == {"DP": "42", "DB": True}


def test_parse_variant_line_errors():
    with pytest.raises(VCFParseError, match="at least 8"):
        parse_variant_line("chr1\t100\t.\tA\tG", line_num=1)

    with pytest.raises(VCFParseError, match="invalid POS"):
        parse_variant_line("chr1\tabc\t.\tA\tG\t50\tPASS\t.", line_num=2)

    with pytest.raises(VCFParseError, match="invalid QUAL"):
        parse_variant_line("chr1\t100\t.\tA\tG\tnot_a_float\tPASS\t.", line_num=3)