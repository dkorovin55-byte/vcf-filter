from pathlib import Path
from types import GeneratorType

from vcf_filter.filters import FilterConfig, FilterStats, filter_variants
from vcf_filter.parser import iter_variants, parse_variant_line

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_filter_variants_is_streaming_generator() -> None:
    stream = filter_variants(iter_variants(SAMPLE_VCF), FilterConfig())
    assert isinstance(stream, GeneratorType)
    assert len(list(stream)) == 10


def test_combined_filters_and_stats() -> None:
    config = FilterConfig(
        min_qual=30.0,
        max_af=0.01,
        pass_only=True,
        keep_missing_qual=False,
        keep_missing_af=True,
    )
    stats = FilterStats()

    kept = list(filter_variants(iter_variants(SAMPLE_VCF), config, stats=stats))
    kept_genes = [v.value("GENE") for v in kept]

    # BRCA1, TP53 pass; PCSK9 passes via first ALT AF=0.002; APOE passes via keep_missing_af=True
    assert kept_genes == ["TP53", "BRCA1", "PCSK9", "APOE"]
    assert stats.total == 9
    assert stats.passed == 4
    assert stats.filtered_out == 5
    assert stats.failed_pass == 2  # TTN (LowQual), MECP2 (.)
    assert stats.failed_qual == 1  # HBB (.)
    assert stats.failed_af == 2  # BRCA2 (0.32), CFTR (0.015)


def test_missing_qual_and_af_flags() -> None:
    config = FilterConfig(
        min_qual=30.0,
        max_af=0.01,
        pass_only=True,
        keep_missing_qual=True,
        keep_missing_af=False,
    )

    kept = list(filter_variants(iter_variants(SAMPLE_VCF), config))
    kept_genes = [v.value("GENE") for v in kept]

    # Now HBB (missing QUAL) is kept, while APOE (missing AF) is dropped
    assert kept_genes == ["TP53", "BRCA1", "PCSK9", "HBB"]


def test_chromosome_filter_uses_frozenset_and_preserves_lazy_info() -> None:
    config = FilterConfig(chroms=frozenset({"chr17"}))
    assert isinstance(config.chroms, frozenset)

    variants = list(iter_variants(SAMPLE_VCF))
    stats = FilterStats()
    kept = list(filter_variants(variants, config, stats=stats))

    assert len(kept) == 2
    assert stats.failed_chrom == 7
    # Filtered-out variants never triggered lazy INFO parsing
    non_chr17 = [v for v in variants if v.chrom != "chr17"]
    assert all(v._info_cache is None for v in non_chr17)


def test_custom_af_field_filter() -> None:
    v_rare = parse_variant_line("chr1\t100\t.\tA\tG\t80\tPASS\tAF=0.5;gnomAD_AF=0.0002", 1)
    v_common = parse_variant_line("chr1\t200\t.\tA\tG\t80\tPASS\tAF=0.5;gnomAD_AF=0.25", 2)

    config = FilterConfig(max_af=0.01, af_field="gnomAD_AF")
    kept = list(filter_variants([v_rare, v_common], config))
    assert [v.variant.pos for v in kept] == [100]


def test_exclude_hom_ref_genotype_filter() -> None:
    v_hom_ref = parse_variant_line("chr1\t100\t.\tA\tG\t90\tPASS\tAF=0.001\tGT\t0/0\t./.", 1)
    v_het = parse_variant_line("chr1\t200\t.\tA\tG\t90\tPASS\tAF=0.001\tGT\t0/0\t0/1", 2)
    v_no_gt = parse_variant_line("chr1\t300\t.\tA\tG\t90\tPASS\tAF=0.001", 3)

    stats = FilterStats()
    config = FilterConfig(exclude_hom_ref=True)
    kept = list(filter_variants([v_hom_ref, v_het, v_no_gt], config, stats=stats))

    assert [v.variant.pos for v in kept] == [200, 300]
    assert stats.failed_genotype == 1
    assert v_hom_ref._info_cache is None
