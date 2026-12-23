from pathlib import Path
from types import GeneratorType

from vcf_filter.filters import FilterConfig, FilterStats, filter_variants
from vcf_filter.parser import iter_variants

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_filter_variants_is_streaming_generator():
    stream = filter_variants(iter_variants(SAMPLE_VCF), FilterConfig())
    assert isinstance(stream, GeneratorType)
    assert len(list(stream)) == 9


def test_combined_filters_and_stats():
    config = FilterConfig(
        min_qual=30.0,
        max_af=0.01,
        pass_only=True,
        keep_missing_qual=False,
        keep_missing_af=True,
    )
    stats = FilterStats()

    kept = list(filter_variants(iter_variants(SAMPLE_VCF), config, stats=stats))
    kept_genes = [v.gene for v in kept]

    # BRCA1, TP53 pass; PCSK9 passes via min_af=0.002; APOE passes via keep_missing_af=True
    assert kept_genes == ["BRCA1", "TP53", "PCSK9", "APOE"]
    assert stats.total == 9
    assert stats.passed == 4
    assert stats.filtered_out == 5
    assert stats.failed_pass == 2  # TTN (LowQual), MECP2 (.)
    assert stats.failed_qual == 1  # HBB (.)
    assert stats.failed_af == 2    # BRCA2 (0.32), CFTR (0.015)


def test_missing_qual_and_af_flags():
    config = FilterConfig(
        min_qual=30.0,
        max_af=0.01,
        pass_only=True,
        keep_missing_qual=True,
        keep_missing_af=False,
    )

    kept = list(filter_variants(iter_variants(SAMPLE_VCF), config))
    kept_genes = [v.gene for v in kept]

    # Now HBB (missing QUAL) is kept, while APOE (missing AF) is dropped
    assert kept_genes == ["BRCA1", "TP53", "PCSK9", "HBB"]


def test_chromosome_filter():
    config = FilterConfig(chroms=("chr17",))
    stats = FilterStats()

    kept = list(filter_variants(iter_variants(SAMPLE_VCF), config, stats=stats))
    assert [v.gene for v in kept] == ["BRCA1", "TP53"]
    assert stats.failed_chrom == 7