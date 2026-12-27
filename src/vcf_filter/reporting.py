from __future__ import annotations

import csv
import heapq
import html
import os
import shutil
import stat
import tempfile
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from types import MappingProxyType
from typing import IO

from .filters import FilterStats
from .scoring import SCORING_VERSION, ScoredVariant

CSV_COLUMNS = (
    "chrom",
    "pos",
    "id",
    "ref",
    "alt",
    "alt_index",
    "variant_type",
    "gene",
    "qual",
    "min_af",
    "af_field",
    "filter",
    "impact",
    "clnsig",
    "clnrevstat",
    "depth",
    "in_dbsnp",
    "actionable_gene",
    "source",
    "transcript",
    "consequence",
    "gt_status",
    "unresolved",
    "score",
    "tier",
    "reasons",
    "model",
)


def _safe(value: str) -> str:
    if value.startswith(("\t", "\r", "\n")) or value.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + value
    return value


def _variant_to_csv_row(item: ScoredVariant, safe: bool = False) -> tuple[str, ...]:
    a = item.annotated
    v = a.variant
    al = a.allele
    row = (
        v.chrom,
        str(v.pos),
        v.variant_id or ".",
        v.ref,
        al.alt,
        str(al.alt_index),
        a.variant_type,
        a.gene or ".",
        "" if v.qual is None else repr(v.qual),
        "" if al.af is None else repr(al.af),
        al.af_field,
        ";".join(v.filter_status) or ".",
        a.impact or ".",
        a.clnsig or ".",
        a.review_status or ".",
        "" if a.depth is None else str(a.depth),
        str(a.in_dbsnp).lower(),
        str(a.is_actionable_gene).lower(),
        a.effect.source,
        a.effect.transcript or ".",
        a.effect.consequence or ".",
        al.genotype_status.value if al.genotype_status else "unchecked",
        str(a.unresolved).lower(),
        f"{item.score:.2f}",
        item.tier,
        "; ".join(item.reasons),
        SCORING_VERSION,
    )
    return tuple(map(_safe, row)) if safe else row


@dataclass(frozen=True, slots=True)
class TopVariantRecord:
    """Flat display projection. Never retain the parent Variant or its caches."""

    score: float
    tier: str
    gene: str | None
    locus: str
    change: str
    kind: str
    impact: str
    clinical: str
    af: str
    qual: str
    reasons: str
    source: str

    @classmethod
    def project(cls, item: ScoredVariant) -> TopVariantRecord:
        a = item.annotated
        v = a.variant
        return cls(
            item.score,
            item.tier,
            a.gene,
            f"{v.chrom}:{v.pos}",
            f"{v.ref}→{a.allele.alt} (#{a.allele.alt_index})",
            a.variant_type,
            a.impact or "—",
            " · ".join(x for x in (a.clnsig, a.review_status) if x) or "—",
            repr(a.allele.af) if a.allele.af is not None else "—",
            repr(v.qual) if v.qual is not None else "—",
            "; ".join(item.reasons) or "—",
            " · ".join(
                x
                for x in (
                    a.effect.source,
                    a.effect.transcript,
                    a.effect.consequence,
                    "unresolved" if a.unresolved else "",
                )
                if x
            ),
        )


@dataclass(frozen=True, slots=True)
class ReportSummary:
    scored_count: int
    tier_counts: Mapping[str, int] = field(default_factory=dict)
    type_counts: Mapping[str, int] = field(default_factory=dict)
    top_variants: tuple[TopVariantRecord, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "tier_counts", MappingProxyType(dict(self.tier_counts)))
        object.__setattr__(self, "type_counts", MappingProxyType(dict(self.type_counts)))


def _esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def _panel(title: str, values: Mapping[str, object]) -> str:
    cells = "".join(
        f'<div class="mini-stat"><span>{_esc(k)}</span><strong>{_esc(v)}</strong></div>'
        for k, v in values.items()
    )
    return (
        f'<section class="panel"><h2>{_esc(title)}</h2><div class="grid-4">{cells}</div></section>'
    )


def render_html_report(
    summary: ReportSummary,
    filter_stats: FilterStats | None = None,
    input_name: str = "input.vcf",
    top_n: int = 20,
    configuration: Mapping[str, object] | None = None,
) -> str:
    s = filter_stats
    total = s.total if s else "—"
    passed = s.passed if s else "—"
    filtered_out = s.filtered_out if s else "—"
    critical_high = summary.tier_counts.get("CRITICAL", 0) + summary.tier_counts.get("HIGH", 0)
    filter_rows = _panel("Run configuration", configuration) if configuration else ""
    if s:
        filter_rows += _panel(
            "Records · first rejection",
            {
                "Failed CHROM": s.failed_chrom,
                "Failed FILTER": s.failed_pass,
                "Failed QUAL": s.failed_qual,
                "No reportable ALT": s.no_alt,
                "Failed GT": s.failed_genotype,
                "Failed AF": s.failed_af,
            },
        )
        filter_rows += _panel(
            "Alleles",
            {
                "Evaluated for AF": s.alleles_evaluated,
                "Passed": s.alleles_passed,
                "Missing AF": s.missing_af,
                "Measured AF": s.alleles_evaluated - s.missing_af,
                "GT unavailable (filter requested)": s.gt_unavailable,
                "Unresolved (passed)": s.unresolved_annotations,
            },
        )
    tiers = ("CRITICAL", "HIGH", "MEDIUM", "LOW")
    tier_badges = "".join(
        f'<div class="mini-stat"><span class="badge tier-{t.lower()}">{t}</span>'
        f"<strong>{summary.tier_counts.get(t, 0)}</strong></div>"
        for t in tiers
    )
    rows = []
    for rank, r in enumerate(summary.top_variants[:top_n], 1):
        css = r.tier.lower() if r.tier in tiers else "low"
        cells = (
            f"{r.score:.1f}",
            r.gene or "—",
            r.locus,
            r.change,
            r.kind,
            r.impact,
            r.source,
            r.clinical,
            r.af,
            r.qual,
            r.reasons,
        )
        rows.append(
            f'<tr><td>{rank}</td><td><span class="badge tier-{css}">{_esc(r.tier)}</span></td>'
            + "".join(f"<td>{_esc(value)}</td>" for value in cells)
            + "</tr>"
        )
    subtitle_note = "Deterministic triage heuristic · no clinical classification"
    table_heading = f"Top-{top_n} Prioritized Alleles" if top_n else "Prioritized Alleles"
    empty = (
        "Top-N table disabled (--top-n 0)."
        if top_n == 0
        else "No variants passed the selected filters."
    )
    table_body = "\n".join(rows) or f'<tr><td colspan="13" class="empty">{empty}</td></tr>'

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
    .card, .panel {{
      background: var(--card); border: 1px solid var(--border); border-radius: 10px;
      padding: 16px 18px; margin-bottom: 18px;
    }}
    .card span {{ display: block; color: var(--muted); font-size: 0.85rem; }}
    .card strong {{ display: block; font-size: 1.6rem; margin-top: 4px; }}
    .panel h2 {{ margin: 0 0 12px; font-size: 1.05rem; }}
    .mini-stat {{ gap: 10px; overflow-wrap: anywhere; flex-wrap: wrap;
      display: flex; justify-content: space-between; align-items: center;
      padding: 10px 12px; border: 1px solid var(--border); border-radius: 8px;
    }}
    .table-wrap {{ overflow-x: auto; }}
    table {{ width: 100%; border-collapse: collapse; font-size: 0.88rem; }}
    th, td {{ padding: 10px 10px; border-bottom: 1px solid var(--border); text-align: left; white-space: nowrap; }}
    th {{ background: #f1f5f9; font-weight: 600; color: #334155; }}
    td:last-child {{ white-space: normal; min-width: 240px; color: #475569; font-size: 0.82rem; }}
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
      <div class="card"><span>Records scanned</span><strong>{total}</strong></div>
      <div class="card"><span>Records passing</span><strong>{passed}</strong></div>
      <div class="card"><span>Records rejected</span><strong>{filtered_out}</strong></div>
      <div class="card"><span>Critical / high ALTs</span><strong>{critical_high}</strong></div>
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
              <th>Change</th><th>Type</th><th>Impact</th><th>Source / transcript</th><th>ClinVar</th>
              <th>ALT AF</th><th>QUAL</th><th>Score Breakdown</th>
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


def check_paths(inputs: Iterable[Path], outputs: Iterable[Path]) -> None:
    seen = list(inputs)
    for path in outputs:
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise ValueError(f"Unsafe output path: {path}")
        for other in seen:
            if path.resolve() == other.resolve() or (
                path.exists() and other.exists() and path.samefile(other)
            ):
                raise ValueError(f"Paths must be distinct: {other} and {path}")
        seen.append(path)


@contextmanager
def _staged(paths: list[Path]) -> Iterator[dict[Path, IO[str]]]:
    files: dict[Path, IO[str]] = {}
    with ExitStack() as cleanup:
        with ExitStack() as handles:
            for target in paths:
                target.parent.mkdir(parents=True, exist_ok=True)
                f = handles.enter_context(
                    tempfile.NamedTemporaryFile(
                        mode="w", encoding="utf-8", newline="", dir=target.parent, delete=False
                    )
                )
                cleanup.callback(Path(f.name).unlink, missing_ok=True)
                files[target] = f
            yield files
        # Both files are closed and flushed before the first per-file replacement.
        if os.name == "posix":
            for target, handle in files.items():
                if target.exists():
                    os.chmod(handle.name, stat.S_IMODE(target.stat().st_mode) & 0o777)
        _publish(files)


def _publish(files: dict[Path, IO[str]]) -> None:
    """Publish at most two outputs. Restore the first on a failed second rename."""
    if not files:
        return
    first, *rest = files
    if not rest:
        os.replace(files[first].name, first)
        return
    second = rest[0]
    # Inspect the staged paths to distinguish interruption before and after
    # each rename. Only safe in a trusted single-writer directory.
    staged_csv = Path(files[first].name)
    staged_html = Path(files[second].name)
    backup: Path | None = None
    if first.exists():
        backup = Path(str(staged_csv) + ".previous")
        try:
            os.link(first, backup)
        except FileExistsError:
            raise
        except OSError:
            # Filesystems without hard links can still support atomic replacement.
            with tempfile.NamedTemporaryFile(dir=first.parent, delete=False) as copy:
                backup = Path(copy.name)
            try:
                shutil.copyfile(first, backup)
                shutil.copymode(first, backup)
            except BaseException:
                backup.unlink(missing_ok=True)
                raise
    try:
        os.replace(staged_csv, first)
        os.replace(staged_html, second)
    except BaseException:
        if not staged_csv.exists() and staged_html.exists():
            if backup is None:
                first.unlink()
            else:
                previous, backup = backup, None
                try:
                    os.replace(previous, first)
                except OSError as exc:
                    raise OSError(
                        f"Could not restore {first}. Previous report at {previous}"
                    ) from exc
        raise
    finally:
        if backup is not None:
            backup.unlink(missing_ok=True)


def write_reports(
    scored_variants: Iterable[ScoredVariant],
    csv_path: str | Path | None = None,
    html_path: str | Path | None = None,
    filter_stats: FilterStats | None = None,
    top_n: int = 20,
    input_name: str = "input.vcf",
    *,
    safe_csv: bool = False,
    configuration: Mapping[str, object] | None = None,
    protected_paths: Iterable[Path] | None = None,
) -> ReportSummary:
    if top_n < 0:
        raise ValueError("top_n must be >= 0")
    paths = [Path(x) for x in (csv_path, html_path) if x is not None]
    if protected_paths is None and any(p.exists() for p in paths):
        raise ValueError("Pass protected_paths=[input_path] before replacing existing reports")
    check_paths(protected_paths or (), paths)
    tiers: Counter[str] = Counter()
    kinds: Counter[str] = Counter()
    heap: list[tuple[float, int, TopVariantRecord]] = []
    count = 0
    with _staged(paths) as files:
        writer = csv.writer(files[Path(csv_path)]) if csv_path is not None else None
        if writer:
            writer.writerow(CSV_COLUMNS)
        for index, item in enumerate(scored_variants):
            count += 1
            tiers[item.tier] += 1
            kinds[item.annotated.variant_type] += 1
            if filter_stats and item.annotated.unresolved:
                filter_stats.unresolved_annotations += 1
            if writer:
                writer.writerow(_variant_to_csv_row(item, safe_csv))
            if top_n and (len(heap) < top_n or item.score > heap[0][0]):
                entry = (item.score, -index, TopVariantRecord.project(item))
                if len(heap) < top_n:
                    heapq.heappush(heap, entry)
                else:
                    heapq.heapreplace(heap, entry)
        result = ReportSummary(count, tiers, kinds, tuple(e[2] for e in sorted(heap, reverse=True)))
        if html_path is not None:
            files[Path(html_path)].write(
                render_html_report(result, filter_stats, input_name, top_n, configuration)
            )
    return result
