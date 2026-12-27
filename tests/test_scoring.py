from pathlib import Path
from types import GeneratorType

from vcf_filter.annotation import annotate_variant, annotate_variants, classify_variant_type
from vcf_filter.filters import FilterConfig, filter_variants
from vcf_filter.parser import iter_variants, parse_variant_line
from vcf_filter.scoring import assign_tier, resolve_clnsig_weight, score_variant, score_variants

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_classify_variant_type_including_vcf43_symbolic_alleles() -> None:
    assert classify_variant_type("G", ("A",)) == "SNV"
    assert classify_variant_type("ATCT", ("A",)) == "INDEL"
    assert classify_variant_type("G", ("GA",)) == "INDEL"
    assert classify_variant_type("AT", ("GC",)) == "MNV"
    assert classify_variant_type("G", ("A", "T")) == "MULTIALLELIC"
    assert classify_variant_type("G", ("*",)) == "SPANNING_DEL"
    assert classify_variant_type("N", ("<DEL>",)) == "SV"
    assert classify_variant_type("G", ("G]chr17:198982]",)) == "BND"
    assert classify_variant_type("G", ()) == "UNKNOWN"


def test_snpeff_ann_fallback_and_highest_impact_selection() -> None:
    line = (
        "chr17\t43094464\t.\tG\tA\t99\tPASS\t"
        "gnomAD_AF=0.0001;CLNSIG=Pathogenic/Likely_pathogenic;"
        "ANN=A|synonymous_variant|LOW|BRCA1|ENSG001,A|stop_gained|HIGH|BRCA1|ENSG001"
    )
    variant = parse_variant_line(line, 1)
    annotated = annotate_variant(variant, af_field="gnomAD_AF")

    assert annotated.gene == "BRCA1"
    assert annotated.impact == "HIGH"
    assert annotated.is_actionable_gene is True
    assert annotated.min_af == 0.0001

    scored = score_variant(annotated)
    # 40 (Pathogenic/Likely_pathogenic) + 25 (HIGH) + 20 (AF<0.001) + 10 (ACMG actionable) = 95
    assert scored.score == 95.0
    assert scored.tier == "CRITICAL"


def test_scoring_is_streaming_generator() -> None:
    stream = score_variants(annotate_variants(iter_variants(SAMPLE_VCF)))
    assert isinstance(stream, GeneratorType)
    assert len(list(stream)) == 10


def test_scoring_and_ranking_on_filtered_sample() -> None:
    config = FilterConfig(min_qual=30.0, max_af=0.01, pass_only=True)
    pipeline = score_variants(annotate_variants(filter_variants(iter_variants(SAMPLE_VCF), config)))
    ranked = sorted(pipeline, key=lambda item: item.score, reverse=True)

    genes = [item.annotated.gene for item in ranked]
    assert genes == ["BRCA1", "TP53", "PCSK9", "APOE"]

    brca1, tp53, pcsk9, apoe = ranked
    assert brca1.score == 100.0
    assert brca1.tier == "CRITICAL"
    assert tp53.score == 90.0
    assert tp53.tier == "CRITICAL"
    assert pcsk9.score == 47.0
    assert pcsk9.tier == "MEDIUM"
    assert apoe.score == 5.0
    assert apoe.tier == "LOW"


def test_benign_variant_clamped_to_zero() -> None:
    all_scored = list(score_variants(annotate_variants(iter_variants(SAMPLE_VCF))))
    brca2 = next(item for item in all_scored if item.annotated.gene == "BRCA2")

    assert brca2.score == 0.0
    assert brca2.tier == "LOW"
    assert any("benign" in r for r in brca2.reasons)


def test_compound_clinvar_clnsig_resolution() -> None:
    assert resolve_clnsig_weight("pathogenic/likely_pathogenic") == 40.0
    assert resolve_clnsig_weight("benign/likely_benign") == -15.0
    assert resolve_clnsig_weight("conflicting_classifications_of_pathogenicity") == 10.0
    assert resolve_clnsig_weight("pathogenic|drug_response") == 45.0
    assert resolve_clnsig_weight("pathogenic|benign") == 10.0
    assert resolve_clnsig_weight("not_provided") is None


def test_assign_tier_boundaries() -> None:
    assert assign_tier(80.0) == "CRITICAL"
    assert assign_tier(60.0) == "HIGH"
    assert assign_tier(35.0) == "MEDIUM"
    assert assign_tier(34.99) == "LOW"
