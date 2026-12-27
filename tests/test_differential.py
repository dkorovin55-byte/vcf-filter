"""Dev-only comparison using the bcftools distribution embedded in pysam."""

from pathlib import Path

import pytest

from vcf_filter.annotation import annotate_variants
from vcf_filter.filters import FilterConfig, filter_variants
from vcf_filter.parser import iter_variants
from vcf_filter.scoring import score_variant


@pytest.mark.parametrize("carriers", [False, True])
def test_bcftools_split(tmp_path: Path, carriers: bool) -> None:
    bcftools = pytest.importorskip("pysam.bcftools")
    src = Path(__file__).parent / "fixtures" / "effects.vcf"
    normalized = tmp_path / "split.vcf"
    normalized.write_text(bcftools.norm("-m", "-any", str(src)))
    flags = ["-i", 'GT="alt"'] if carriers else []
    query = bcftools.query(*flags, "-f", "%CHROM\t%POS\t%ALT\t%INFO/AF\n", str(normalized))
    expected = [tuple(line.split("\t")) for line in query.splitlines()]
    observed = [
        (a.variant.chrom, str(a.variant.pos), a.alt, str(a.af))
        for a in filter_variants(iter_variants(src), FilterConfig(exclude_hom_ref=carriers))
    ]
    assert observed == expected


def test_csq_after_bcftools_split(tmp_path: Path) -> None:
    bcftools = pytest.importorskip("pysam.bcftools")
    original = tmp_path / "original.vcf"
    original.write_text(
        "##fileformat=VCFv4.3\n"
        "##contig=<ID=1,length=1000>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">\n'
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. Format: Allele|Consequence|IMPACT|SYMBOL|ALLELE_NUM">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t10\t.\tA\tG,T\t60\tPASS\tAF=0.1,0.0001;"
        "CSQ=G|stop_gained|HIGH|BRCA1|1,T|synonymous_variant|LOW|OTHER|2\n"
    )
    split = tmp_path / "split.vcf"
    split.write_text(bcftools.norm("-m", "-any", str(original)))
    for path in (original, split):
        hits = annotate_variants(iter_variants(path, strict=True))
        assert [(a.allele.alt, a.gene, a.impact, score_variant(a).score) for a in hits] == [
            ("G", "BRCA1", "HIGH", 35.0),
            ("T", "OTHER", "LOW", 25.0),
        ]


@pytest.mark.parametrize(
    "alt,af", [("C,CT", "0.5,0.001"), ("G,*", ".,0.001"), ("G,<NON_REF>", "0.001,.")]
)
def test_split_indels_missing_and_placeholders(tmp_path: Path, alt: str, af: str) -> None:
    bcftools = pytest.importorskip("pysam.bcftools")
    original = tmp_path / "site.vcf"
    ref = "CTT" if alt == "C,CT" else "A"
    original.write_text(
        "##fileformat=VCFv4.3\n##contig=<ID=1,length=1000>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"1\t40\t.\t{ref}\t{alt}\t60\tPASS\tAF={af}\n"
    )
    split = tmp_path / "split.vcf"
    split.write_text(bcftools.norm("-m", "-any", str(original)))
    expected = [
        row.split("\t") for row in bcftools.query("-f", "%ALT\t%INFO/AF\n", str(split)).splitlines()
    ]
    assert [
        (x.alt, x.af) for x in filter_variants(iter_variants(original, strict=True), FilterConfig())
    ] == [(a, None if value == "." else float(value)) for a, value in expected if a != "<NON_REF>"]
