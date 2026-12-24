from pathlib import Path
from types import GeneratorType

from vcf_filter.annotation import annotate_variants, classify_variant_type
from vcf_filter.filters import FilterConfig, filter_variants
from vcf_filter.parser import iter_variants
from vcf_filter.scoring import assign_tier, score_variants

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_classify_variant_type():
    assert classify_variant_type("G", ("A",)) == "SNV"
    assert classify_variant_type("ATCT", ("A",)) == "INDEL"
    assert classify_variant_type("G", ("GA",)) == "INDEL"
    assert classify_variant_type("AT", ("GC",)) == "MNV"
    assert classify_variant_type("G", ("A", "T")) == "MULTIALLELIC"
    assert classify_variant_type("G", ()) == "UNKNOWN"


def test_scoring_is_streaming_generator():
    stream = score_variants(annotate_variants(iter_variants(SAMPLE_VCF)))
    assert isinstance(stream, GeneratorType)
    assert len(list(stream)) == 9


def test_scoring_and_ranking_on_filtered_sample():
    config = FilterConfig(min_qual=30.0, max_af=0.01, pass_only=True)
    pipeline = score_variants(
        annotate_variants(filter_variants(iter_variants(SAMPLE_VCF), config))
    )
    ranked = sorted(pipeline, key=lambda item: item.score, reverse=True)

    genes = [item.annotated.gene for item in ranked]
    assert genes == ["BRCA1", "TP53", "PCSK9", "APOE"]

    brca1, tp53, pcsk9, apoe = ranked
    assert brca1.score == 100.0
    assert brca1.tier == "CRITICAL"
    assert tp53.score == 90.0
    assert tp53.tier == "CRITICAL"
    assert pcsk9.score == 45.0
    assert pcsk9.tier == "MEDIUM"
    assert apoe.score == 13.0
    assert apoe.tier == "LOW"


def test_benign_variant_clamped_to_zero():
    all_scored = list(score_variants(annotate_variants(iter_variants(SAMPLE_VCF))))
    brca2 = next(item for item in all_scored if item.annotated.gene == "BRCA2")

    assert brca2.score == 0.0
    assert brca2.tier == "LOW"
    assert any("benign" in r for r in brca2.reasons)


def test_assign_tier_boundaries():
    assert assign_tier(80.0) == "CRITICAL"
    assert assign_tier(60.0) == "HIGH"
    assert assign_tier(35.0) == "MEDIUM"
    assert assign_tier(34.99) == "LOW"