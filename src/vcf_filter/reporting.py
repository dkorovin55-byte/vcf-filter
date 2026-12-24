from __future__ import annotations

import csv
import heapq
import html
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

from vcf_filter.filters import FilterStats
from vcf_filter.scoring import ScoredVariant

CSV_COLUMNS = (
    "chrom",
    "pos",
    "id",
    "ref",
    "alt",
    "variant_type",
    "gene",
    "qual",
    "min_af",
    "filter",
    "impact",
    "clnsig",
    "depth",
    "in_dbsnp",
    "actionable_gene",
    "score",
    "tier",
    "reasons",
)


@dataclass(frozen=True, slots=True)
class ReportSummary:
    """Aggregated streaming statistics and Top-N variants collected in a single pass."""

    scored_count: int
    tier_counts: dict[str, int] = field(default_factory=dict)
    type_counts: dict[str, int] = field(default_factory=dict)
    top_variants: tuple[ScoredVariant, ...] = ()


def _variant_to_csv_row(item: ScoredVariant) -> tuple[str, ...]:
    ann = item.annotated
    var = ann.variant
    return (
        var.chrom,
        str(var.pos),
        var.variant_id or ".",
        var.ref,
        ",".join(var.alt) if var.alt else ".",
        ann.variant_type,
        ann.gene or ".",
        "" if var.qual is None else f"{var.qual:g}",
        "" if ann.min_af is None else f"{ann.min_af:g}",
        ";".join(var.filter_status) if var.filter_status else ".",
        ann.impact or ".",
        ann.clnsig or ".",
        "" if ann.depth is None else str(ann.depth),
        "true" if ann.in_dbsnp else "false",
        "true" if ann.is_actionable_gene else "false",
        f"{item.score:.2f}",
        item.tier,
        "; ".join(item.reasons),
    )


def _esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def render_html_report(
    summary: ReportSummary,
    filter_stats: FilterStats | None = None,
    input_name: str = "input.vcf",
    top_n: int = 20,
) -> str:
    """Render a self-contained HTML report with summary cards and Top-N table."""
    total = filter_stats.total if filter_stats is not None else summary.scored_count
    passed = filter_stats.passed if filter_stats is not None else summary.scored_count
    filtered_out = filter_stats.filtered_out if filter_stats is not None else 0
    critical_high = summary.tier_counts.get("CRITICAL", 0) + summary.tier_counts.get("HIGH", 0)

    filter_rows = ""
    if filter_stats is not None:
        filter_rows = f"""
        <section class="panel">
          <h2>Filtering Breakdown</h2>
          <div class="grid-5">
            <div class="mini-stat"><span>Failed FILTER</span><strong>{filter_stats.failed_pass}</strong></div>
            <div class="mini-stat"><span>Failed QUAL</span><strong>{filter_stats.failed_qual}</strong></div>
            <div class="mini-stat"><span>Failed GT</span><strong>{filter_stats.failed_genotype}</strong></div>
            <div class="mini-stat"><span>Failed AF</span><strong>{filter_stats.failed_af}</strong></div>
            <div class="mini-stat"><span>Failed CHROM</span><strong>{filter_stats.failed_chrom}</strong></div>
          </div>
        </section>
        """

    tier_order = ("CRITICAL", "HIGH", "MEDIUM", "LOW")
    tier_badges = "".join(
        f'<div class="mini-stat"><span class="badge tier-{t.lower()}">{t}</span>'
        f"<strong>{summary.tier_counts.get(t, 0)}</strong></div>"
        for t in tier_order
    )

    rows_html: list[str] = []
    for rank, item in enumerate(summary.top_variants, start=1):
        ann = item.annotated
        var = ann.variant
        alt_str = ",".join(var.alt) if var.alt else "."
        af_str = "—" if ann.min_af is None else f"{ann.min_af:g}"
        qual_str = "—" if var.qual is None else f"{var.qual:g}"
        reasons_str = "; ".join(item.reasons) if item.reasons else "—"

        rows_html.append(
            "<tr>"
            f"<td>{rank}</td>"
            f'<td><span class="badge tier-{item.tier.lower()}">{_esc(item.tier)}</span></td>'
            f"<td><strong>{item.score:.1f}</strong></td>"
            f"<td>{_esc(ann.gene or '—')}</td>"
            f"<td><code>{_esc(var.chrom)}:{var.pos}</code></td>"
            f"<td><code>{_esc(var.ref)}→{_esc(alt_str)}</code></td>"
            f"<td>{_esc(ann.variant_type)}</td>"
            f"<td>{_esc(ann.impact or '—')}</td>"
            f"<td>{_esc(ann.clnsig or '—')}</td>"
            f"<td>{_esc(af_str)}</td>"
            f"<td>{_esc(qual_str)}</td>"
            f'<td class="reasons">{_esc(reasons_str)}</td>'
            "</tr>"
        )

    if top_n == 0:
        subtitle_note = "Top-N table disabled (--top-n 0)"
        table_heading = "Top Prioritized Variants (Disabled)"
        table_body = '<tr><td colspan="12" class="empty">Top-N table disabled (--top-n 0).</td></tr>'
    else:
        subtitle_note = f"Showing Top-{top_n} prioritized variants"
        table_heading = f"Top-{top_n} Prioritized Variants"
        table_body = (
            "\n".join(rows_html)
            if rows_html
            else '<tr><td colspan="12" class="empty">No variants passed the selected filters.</td></tr>'
        )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>VCF Filter Report — {_esc(input_name)}</title>
  <style>
    :root {{
      --bg: #f8fafc; --card: #ffffff; --text: #0f172a; --muted: #64748b; --border: #e2e8f0;
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0; padding: 32px 24px; background: var(--bg); color: var(--text);
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; line-height: 1.5;
    }}
    .container {{ max-width: 1200px; margin: 0 auto; }}
    header {{ margin-bottom: 24px; }}
    header h1 {{ margin: 0 0 4px; font-size: 1.65rem; }}
    header p {{ margin: 0; color: var(--muted); font-size: 0.95rem; }}
    .grid-4 {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 14px; }}
    .grid-5 {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 12px; }}
    .card, .panel {{
      background: var(--card); border: 1px solid var(--border); border-radius: 10px;
      padding: 16px 18px; margin-bottom: 18px;
    }}
    .card span {{ display: block; color: var(--muted); font-size: 0.85rem; }}
    .card strong {{ display: block; font-size: 1.6rem; margin-top: 4px; }}
    .panel h2 {{ margin: 0 0 12px; font-size: 1.05rem; }}
    .mini-stat {{
      display: flex; justify-content: space-between; align-items: center;
      padding: 10px 12px; border: 1px solid var(--border); border-radius: 8px;
    }}
    .table-wrap {{ overflow-x: auto; }}
    table {{ width: 100%; border-collapse: collapse; font-size: 0.88rem; }}
    th, td {{ padding: 10px 10px; border-bottom: 1px solid var(--border); text-align: left; white-space: nowrap; }}
    th {{ background: #f1f5f9; font-weight: 600; color: #334155; }}
    td.reasons {{ white-space: normal; min-width: 240px; color: #475569; font-size: 0.82rem; }}
    td.empty {{ text-align: center; color: var(--muted); padding: 24px; }}
    code {{ background: #f1f5f9; padding: 2px 5px; border-radius: 4px; font-size: 0.84rem; }}
    .badge {{
      display: inline-block; padding: 2px 8px; border-radius: 999px;
      font-size: 0.74rem; font-weight: 700; letter-spacing: 0.02em;
    }}
    .tier-critical {{ background: #fee2e2; color: #991b1b; }}
    .tier-high {{ background: #ffedd5; color: #9a3412; }}
    .tier-medium {{ background: #fef9c3; color: #854d0e; }}
    .tier-low {{ background: #e2e8f0; color: #334155; }}
  </style>
</head>
<body>
  <div class="container">
    <header>
      <h1>VCF Variant Prioritization Report</h1>
      <p>Source file: <code>{_esc(input_name)}</code> · {subtitle_note}</p>
    </header>

    <div class="grid-4">
      <div class="card"><span>Total Variants Scanned</span><strong>{total}</strong></div>
      <div class="card"><span>Passed Filters</span><strong>{passed}</strong></div>
      <div class="card"><span>Filtered Out</span><strong>{filtered_out}</strong></div>
      <div class="card"><span>Critical / High Priority</span><strong>{critical_high}</strong></div>
    </div>

    {filter_rows}

    <section class="panel">
      <h2>Priority Tier Distribution</h2>
      <div class="grid-4">{tier_badges}</div>
    </section>

    <section class="panel">
      <h2>{table_heading}</h2>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th>#</th><th>Tier</th><th>Score</th><th>Gene</th><th>Locus</th>
              <th>Change</th><th>Type</th><th>Impact</th><th>ClinVar</th>
              <th>Min AF</th><th>QUAL</th><th>Score Breakdown</th>
            </tr>
          </thead>
          <tbody>
            {table_body}
          </tbody>
        </table>
      </div>
    </section>
  </div>
</body>
</html>
"""


def write_reports(
    scored_variants: Iterable[ScoredVariant],
    csv_path: str | Path | None = None,
    html_path: str | Path | None = None,
    filter_stats: FilterStats | None = None,
    top_n: int = 20,
    input_name: str = "input.vcf",
) -> ReportSummary:
    """Stream scored variants to CSV via csv.writer while keeping Top-K in O(K) memory via heapq."""
    if top_n < 0:
        raise ValueError("top_n must be >= 0")

    tier_counts: Counter[str] = Counter()
    type_counts: Counter[str] = Counter()
    scored_count = 0

    # Min-heap of (score, -index, ScoredVariant) keeps memory O(top_n) and preserves input order on ties.
    top_heap: list[tuple[float, int, ScoredVariant]] = []

    csv_file = None
    writer = None

    try:
        if csv_path is not None:
            csv_target = Path(csv_path)
            csv_target.parent.mkdir(parents=True, exist_ok=True)
            csv_file = csv_target.open("w", encoding="utf-8", newline="")
            writer = csv.writer(csv_file)
            writer.writerow(CSV_COLUMNS)

        for idx, item in enumerate(scored_variants):
            scored_count += 1
            tier_counts[item.tier] += 1
            type_counts[item.annotated.variant_type] += 1

            if writer is not None:
                writer.writerow(_variant_to_csv_row(item))

            if top_n > 0:
                entry = (item.score, -idx, item)
                if len(top_heap) < top_n:
                    heapq.heappush(top_heap, entry)
                elif entry > top_heap[0]:
                    heapq.heapreplace(top_heap, entry)
    finally:
        if csv_file is not None:
            csv_file.close()

    top_variants = tuple(
        item for _, _, item in sorted(top_heap, key=lambda x: (x[0], x[1]), reverse=True)
    )
    summary = ReportSummary(
        scored_count=scored_count,
        tier_counts=dict(tier_counts),
        type_counts=dict(type_counts),
        top_variants=top_variants,
    )

    if html_path is not None:
        html_target = Path(html_path)
        html_target.parent.mkdir(parents=True, exist_ok=True)
        html_content = render_html_report(
            summary=summary,
            filter_stats=filter_stats,
            input_name=input_name,
            top_n=top_n,
        )
        html_target.write_text(html_content, encoding="utf-8")

    return summary