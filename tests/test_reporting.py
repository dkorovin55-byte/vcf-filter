import csv
from pathlib import Path

from vcf_filter.annotation import annotate_variants
from vcf_filter.filters import FilterConfig, FilterStats, filter_variants
from vcf_filter.parser import iter_variants
from vcf_filter.reporting import CSV_COLUMNS, write_reports
from vcf_filter.scoring import score_variants

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_write_reports_csv_html_and_top_n(tmp_path: Path):
    csv_out = tmp_path / "variants.csv"
    html_out = tmp_path / "report.html"

    config = FilterConfig(min_qual=30.0, max_af=0.01, pass_only=True)
    stats = FilterStats()
    pipeline = score_variants(
        annotate_variants(filter_variants(iter_variants(SAMPLE_VCF), config, stats=stats))
    )

    summary = write_reports(
        pipeline,
        csv_path=csv_out,
        html_path=html_out,
        filter_stats=stats,
        top_n=2,
        input_name="sample.vcf",
    )

    # Summary checks
    assert summary.scored_count == 4
    assert summary.tier_counts["CRITICAL"] == 2
    assert summary.tier_counts["MEDIUM"] == 1
    assert summary.tier_counts["LOW"] == 1
    assert [v.annotated.gene for v in summary.top_variants] == ["BRCA1", "TP53"]

    # CSV contains all 4 passed variants
    with csv_out.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        assert tuple(reader.fieldnames or ()) == CSV_COLUMNS
        rows = list(reader)

    assert len(rows) == 4
    assert [r["gene"] for r in rows] == ["BRCA1", "TP53", "PCSK9", "APOE"]
    assert rows[0]["score"] == "100.00"

    # HTML contains Top-2 genes and summary stats, excludes lower-ranked variants from table
    html_text = html_out.read_text(encoding="utf-8")
    assert "VCF Variant Prioritization Report" in html_text
    assert "BRCA1" in html_text
    assert "TP53" in html_text
    assert "APOE" not in html_text


def test_write_reports_empty_stream(tmp_path: Path):
    html_out = tmp_path / "empty.html"
    stats = FilterStats(total=5, passed=0, failed_qual=5)

    summary = write_reports(
        [],
        csv_path=None,
        html_path=html_out,
        filter_stats=stats,
        top_n=10,
        input_name="empty.vcf",
    )

    assert summary.scored_count == 0
    assert summary.top_variants == ()
    assert "No variants passed the selected filters." in html_out.read_text(encoding="utf-8")