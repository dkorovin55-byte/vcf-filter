import csv
from pathlib import Path

from vcf_filter.annotation import annotate_variants
from vcf_filter.filters import FilterConfig, FilterStats, filter_variants
from vcf_filter.parser import iter_variants, parse_variant_line
from vcf_filter.reporting import CSV_COLUMNS, write_reports
from vcf_filter.scoring import score_variants

SAMPLE_VCF = Path(__file__).parent / "fixtures" / "sample.vcf"


def test_write_reports_csv_html_and_top_n(tmp_path: Path) -> None:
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

    assert summary.scored_count == 4
    assert summary.tier_counts["CRITICAL"] == 2
    assert summary.tier_counts["MEDIUM"] == 1
    assert summary.tier_counts["LOW"] == 1
    assert [v.gene for v in summary.top_variants] == ["BRCA1", "TP53"]

    with csv_out.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        assert tuple(reader.fieldnames or ()) == CSV_COLUMNS
        rows = list(reader)

    assert len(rows) == 4
    assert [r["gene"] for r in rows] == ["TP53", "BRCA1", "PCSK9", "APOE"]
    assert rows[1]["score"] == "100.00"
    assert rows[2]["score"] == "47.00"
    assert rows[3]["score"] == "5.00"

    html_text = html_out.read_text(encoding="utf-8")
    assert "VCF Variant Prioritization Report" in html_text
    assert "Failed GT" in html_text
    assert "BRCA1" in html_text
    assert "TP53" in html_text
    assert "APOE" not in html_text


def test_write_reports_empty_stream(tmp_path: Path) -> None:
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


def test_write_reports_top_n_zero_with_passed_variants(tmp_path: Path) -> None:
    html_out = tmp_path / "top0.html"
    stats = FilterStats()
    pipeline = score_variants(
        annotate_variants(filter_variants(iter_variants(SAMPLE_VCF), FilterConfig(), stats=stats))
    )

    summary = write_reports(
        pipeline,
        html_path=html_out,
        filter_stats=stats,
        top_n=0,
        input_name="sample.vcf",
    )

    assert summary.scored_count == 10
    assert summary.top_variants == ()
    html_text = html_out.read_text(encoding="utf-8")
    assert "Top-N table disabled (--top-n 0)." in html_text
    assert "No variants passed the selected filters." not in html_text


def test_heapq_tie_breaking_preserves_input_order() -> None:
    # Three variants with identical priority scores (HIGH + AF<0.001 = 45)
    variants = [
        parse_variant_line(f"chr1\t{pos}\t.\tA\tG\t80\tPASS\tAF=0.0005;GENE=GENE{i};IMPACT=HIGH", i)
        for i, pos in enumerate((100, 200, 300), start=1)
    ]
    scored = score_variants(annotate_variants(variants))
    summary = write_reports(scored, top_n=2)

    assert len(summary.top_variants) == 2
    assert [v.gene for v in summary.top_variants] == ["GENE1", "GENE2"]
    assert all(v.score == 45.0 for v in summary.top_variants)


def test_html_report_escapes_xss_payloads(tmp_path: Path) -> None:
    html_out = tmp_path / "xss.html"
    variant = parse_variant_line(
        'chr1\t100\t.\tA\tG\t90\tPASS\tAF=0.0001;GENE=<script>alert("x")</script>;IMPACT=HIGH',
        1,
    )
    scored = score_variants(annotate_variants([variant]))

    write_reports(
        scored,
        html_path=html_out,
        top_n=5,
        input_name="bad_<img src=x onerror=1>.vcf",
    )

    html_text = html_out.read_text(encoding="utf-8")
    assert "<script>" not in html_text
    assert "&lt;script&gt;alert(&quot;x&quot;)&lt;/script&gt;" in html_text
    assert "&lt;img src=x onerror=1&gt;" in html_text
