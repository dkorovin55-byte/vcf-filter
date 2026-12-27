from pathlib import Path

import pytest

from vcf_filter.alleles import decompose_multiallelic
from vcf_filter.annotation import annotate_variant, annotate_variants, classify_variant_type
from vcf_filter.filters import FilterConfig, FilterStats, evaluate_variant, filter_variants
from vcf_filter.models import FieldSpec, GenotypeStatus, VCFHeader, VCFParseError
from vcf_filter.parser import iter_variants, parse_variant_line
from vcf_filter.scoring import resolve_clnsig_weight, score_variant

EFFECTS = Path(__file__).parent / "fixtures" / "effects.vcf"


def test_published_annotation_examples() -> None:
    effects = list(annotate_variants(iter_variants(EFFECTS, strict=True)))
    assert [
        (a.allele.alt, a.effect.source, a.gene, a.impact, a.effect.transcript) for a in effects
    ] == [
        ("A", "ANN", "NOC2L", "HIGH", "ENST00000327044"),
        ("T", "ANN", "NOC2L", "MODERATE", "ENST00000327044"),
        ("C", "CSQ", "MRPL39", "MODERATE", "ENST00000419219"),
    ]
    stats = FilterStats()
    passing = list(
        filter_variants(iter_variants(EFFECTS), FilterConfig(exclude_hom_ref=True), stats)
    )
    assert [(x.alt_index, x.af) for x in passing] == [(2, 0.001), (1, 0.02)]
    assert stats.total == stats.passed == stats.alleles_passed == 2


@pytest.mark.parametrize(
    ("ref", "alt", "csq", "idx"),
    [
        ("GA", "G", "-", "1"),
        ("A", "AT", "T", "1"),
        ("AC", "TC", "T", "1"),
        ("A", "G,GA", "G", "2"),
        ("A", "G,T", "T", "2"),
        ("N", "<DEL>", "<DEL>", "1"),
    ],
)
def test_vep_reordered_fields(tmp_path: Path, ref: str, alt: str, csq: str, idx: str) -> None:
    path = tmp_path / "variants.vcf"
    number = idx if alt == "G,GA" else ""
    path.write_text(
        "##fileformat=VCFv4.3\n"
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP, Format: Feature|IMPACT|Allele|SYMBOL|Consequence|ALLELE_NUM">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"1\t4\t.\t{ref}\t{alt}\t40\tPASS\tCSQ=TX|LOW|{csq}|ABC|synonymous_variant&splice_region_variant|{number}\n"
    )
    selected = [a for a in annotate_variants(iter_variants(path)) if a.effect.source == "CSQ"]
    assert len(selected) == 1
    hit = selected[0]
    assert (hit.allele.alt_index, hit.gene, hit.effect.transcript) == (int(idx), "ABC", "TX")
    assert hit.effect.consequence == "synonymous_variant&splice_region_variant"


def test_ambiguous_vep_and_scalar_clinvar_unassigned() -> None:
    h = VCFHeader(schema={"CSQ": FieldSpec(".", "String", ("Allele", "SYMBOL", "IMPACT"))})
    v = parse_variant_line(
        "1\t10\t.\tA\tG,AG\t.\tPASS\tCSQ=G|BRCA1|HIGH;CLNSIG=Pathogenic", header=h
    )
    assert all(a.unresolved and a.gene is None and a.clnsig is None for a in annotate_variants([v]))
    with pytest.raises(ValueError):
        annotate_variant(v)


def test_allele_cardinality_and_missing_slots() -> None:
    h = VCFHeader(schema={"GENE": FieldSpec("R", "String"), "IMPACT": FieldSpec("A", "String")})
    v = parse_variant_line(
        "1\t10\t.\tA\tG,T\t.\tPASS\tAF=.,0.01;GENE=.,A1,B1;IMPACT=LOW,HIGH", header=h
    )
    assert v.af_values is v.af_values and v.af_values == (None, 0.01)
    assert v.min_af == 0.01
    stats = FilterStats()
    kept = list(annotate_variants(filter_variants([v], FilterConfig(keep_missing_af=False), stats)))
    assert [(a.gene, a.impact, a.allele.alt, a.min_af) for a in kept] == [("B1", "HIGH", "T", 0.01)]
    assert stats.missing_af == 1 and stats.alleles_evaluated == 2 and stats.passed == 1
    bad = parse_variant_line("1\t10\t.\tA\tG,T\t.\tPASS\tGENE=X", header=h)
    with pytest.raises(VCFParseError):
        list(annotate_variants([bad]))


@pytest.mark.parametrize(
    "gt,status",
    [
        ("0/0", GenotypeStatus.HOM_REF),
        ("./.", GenotypeStatus.NO_CALL),
        ("0/.", GenotypeStatus.PARTIAL),
        ("0/1", GenotypeStatus.ALT),
        ("0|0\t./.", GenotypeStatus.PARTIAL),
        ("0/0\t1\t0/0", GenotypeStatus.ALT),
    ],
)
def test_gt_status(gt: str, status: GenotypeStatus) -> None:
    for fmt, raw in (("GT", gt), ("GT:DP", ":4\t".join(gt.split("\t")) + ":4")):
        v = parse_variant_line(f"1\t1\t.\tA\tG\t60\tPASS\t.\t{fmt}\t{raw}")
        assert v.genotypes().status is status
        assert v.genotypes() is v.genotypes()
        assert v.samples == tuple(raw.split("\t"))


@pytest.mark.parametrize("alt", ["<NON_REF>", "<*>", "."])
def test_reference_records(alt: str) -> None:
    v = parse_variant_line(f"1\t11\t.\tA\t{alt}\t14\tPASS\t.")
    assert evaluate_variant(v, FilterConfig()) == "no_alt"
    assert list(decompose_multiallelic(v)) == []
    assert classify_variant_type(v.ref, v.alt) in ("NON_REF", "UNKNOWN")


def test_mixed_placeholder_indices() -> None:
    v = parse_variant_line("1\t12\t.\tA\t<NON_REF>,T\t50\tPASS\tAF=.,0.004")
    assert [(a.alt_index, a.af) for a in decompose_multiallelic(v)] == [(2, 0.004)]


def test_clinvar_and_gene_coherence() -> None:
    prefix = "1\t1\t.\tA\tG\t99\tPASS\t"
    a = annotate_variant(
        parse_variant_line(
            prefix + "GENEINFO=BRCA1:672;CLNREVSTAT=criteria_provided;CLNSIG=Benign;AF=0.0001"
        )
    )
    assert a.gene == "BRCA1" and a.review_status == "criteria_provided"
    assert a.is_actionable_gene and score_variant(a).score == 0
    b = annotate_variant(parse_variant_line(prefix + "GENE=BRCA1;ANN=G|x|HIGH|OTHER"))
    assert b.unresolved and b.gene == "BRCA1" and b.impact is None
    c = annotate_variant(parse_variant_line(prefix + "IMPACT=HIGH;ANN=G|x|LOW|GENE2"))
    assert (c.gene, c.impact) == ("GENE2", "LOW")
    assert annotate_variant(parse_variant_line(prefix + "GENEINFO=A:1|B:2")).gene is None


@pytest.mark.parametrize(
    "term,weight",
    [
        ("Pathogenic|Likely_pathogenic", 40.0),
        ("Benign,Likely_benign", -15.0),
        ("Benign|Pathogenic", 10.0),
        ("conflicting_interpretations_of_pathogenicity", 10.0),
        ("Likely_benign", -10.0),
        ("drug_response", None),
    ],
)
def test_clinvar_terms(term: str, weight: float | None) -> None:
    assert resolve_clnsig_weight(term) == weight


@pytest.mark.parametrize(
    "af,expected", [(".", 0), ("0.0009", 20), ("0.001", 12), ("0.01", 5), ("0.05", 0)]
)
def test_frequency_boundaries(af: str, expected: int) -> None:
    a = annotate_variant(parse_variant_line(f"1\t1\t.\tA\tT\t.\tPASS\tAF={af};IMPACT=MODIFIER"))
    assert score_variant(a).score == expected


@pytest.mark.parametrize(
    ("alt", "csq"),
    [
        ("T", "G|HIGH|BRCA1|1"),
        ("T", "T|HIGH|BRCA1|0"),
        ("T", "T|HIGH|BRCA1|x"),
        ("T", "T|HIGH|BRCA1|2"),
        ("T", "T|HIGH|BRCA1|1,T|LOW|OTHER|2"),
        ("T", "G|HIGH|BRCA1|1,T|LOW|OTHER|1"),
        ("T", "|HIGH|BRCA1|1"),
        ("G,T", "T|HIGH|BRCA1|1"),
        ("AT", "T|HIGH|BRCA1|1,AT|LOW|OTHER|2"),
    ],
)
def test_inconsistent_csq_is_withheld(alt: str, csq: str) -> None:
    spec = FieldSpec(".", "String", ("Allele", "IMPACT", "SYMBOL", "ALLELE_NUM"))
    v = parse_variant_line(
        f"1\t10\t.\tA\t{alt}\t60\tPASS\tCSQ={csq}", header=VCFHeader(schema={"CSQ": spec})
    )
    for hit in annotate_variants([v]):
        assert hit.unresolved and hit.gene is None and hit.impact is None
        assert score_variant(hit).score == 0


def test_csq_number_only_schema() -> None:
    spec = FieldSpec(".", "String", ("ALLELE_NUM", "SYMBOL"))
    header = VCFHeader(schema={"CSQ": spec})
    v = parse_variant_line("1\t10\t.\tA\tG,T\t60\tPASS\tCSQ=1|ABC,2|XYZ", header=header)
    assert [hit.gene for hit in annotate_variants([v])] == ["ABC", "XYZ"]
    single = parse_variant_line("1\t10\t.\tA\tT\t60\tPASS\tCSQ=1|ABC,2|XYZ", header=header)
    assert annotate_variant(single).unresolved
