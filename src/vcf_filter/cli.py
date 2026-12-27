from __future__ import annotations

import argparse
import gzip
import signal
import sys
import zlib
from collections.abc import Iterable, Iterator, Sequence
from pathlib import Path
from types import FrameType

from vcf_filter import __version__
from vcf_filter.annotation import DEFAULT_ACTIONABLE_GENES, annotate_variants
from vcf_filter.filters import FilterConfig, FilterStats, filter_variants
from vcf_filter.parser import VCFParseError, open_vcf_stream
from vcf_filter.reporting import write_reports
from vcf_filter.scoring import SCORING_VERSION, score_variants

from .alleles import AlleleView


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="vcf-filter",
        description="Stream, filter, annotate, and prioritize genomic variants from VCF files.",
    )
    parser.add_argument(
        "input",
        type=Path,
        help="Path to input .vcf, .vcf.gz, or .vcf.bgz file.",
    )
    parser.add_argument(
        "--min-qual",
        type=float,
        default=None,
        help="Minimum QUAL score required to keep a variant.",
    )
    parser.add_argument(
        "--max-af",
        type=float,
        default=None,
        help="Maximum frequency for each individual ALT (0.0 to 1.0).",
    )
    parser.add_argument(
        "--af-field",
        type=str,
        default=None,
        help="INFO frequency key (default AF). An explicit key requires a measured value if ALTs reach the AF check.",
    )
    parser.add_argument(
        "--pass-only",
        action="store_true",
        help="Keep only variants with FILTER == PASS.",
    )
    parser.add_argument(
        "--exclude-hom-ref",
        action="store_true",
        help="Require a called copy of each ALT when GT is available.",
    )
    parser.add_argument(
        "--keep-missing-qual",
        action="store_true",
        help="Keep variants with missing QUAL ('.') even when --min-qual is set.",
    )
    parser.add_argument(
        "--drop-missing-af",
        action="store_true",
        help="Drop ALTs with missing frequency, even without --max-af.",
    )
    parser.add_argument(
        "--chroms",
        nargs="+",
        default=None,
        help="Optional list of chromosomes to include (e.g. --chroms chr17 chr13).",
    )
    parser.add_argument(
        "--csv",
        type=Path,
        default=None,
        help="Output path for filtered & scored CSV file.",
    )
    parser.add_argument(
        "--html",
        type=Path,
        default=None,
        help="Output path for self-contained HTML summary report.",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=20,
        help="Number of top-scoring variants to display in the HTML report (default: 20).",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Validate INFO, AF, genotypes, record terminators and BGZF boundaries before filtering.",
    )
    parser.add_argument(
        "--safe-csv",
        action="store_true",
        help="Prefix possible spreadsheet formulas with an apostrophe.",
    )
    parser.add_argument(
        "--gene-panel", type=Path, help="Replace the default gene set with one symbol per line."
    )
    return parser


def _config(args: argparse.Namespace) -> FilterConfig:
    if args.top_n < 0:
        raise ValueError("--top-n must be >= 0.")
    return FilterConfig(
        min_qual=args.min_qual,
        max_af=args.max_af,
        af_field=args.af_field.strip() if args.af_field is not None else "AF",
        pass_only=args.pass_only,
        keep_missing_qual=args.keep_missing_qual,
        keep_missing_af=not args.drop_missing_af,
        exclude_hom_ref=args.exclude_hom_ref,
        chroms=frozenset(args.chroms) if args.chroms else None,
    )


def _panel(path: Path | None) -> frozenset[str]:
    if path is None:
        return DEFAULT_ACTIONABLE_GENES
    with path.open(encoding="utf-8") as f:
        genes = frozenset(word.upper() for row in f if (word := row.partition("#")[0].strip()))
    if not genes or any(len(gene.split()) != 1 or "," in gene for gene in genes):
        raise ValueError("Expected one gene symbol per line and a nonempty panel")
    return genes


def _checked_af(
    items: Iterable[AlleleView], stats: FilterStats, config: FilterConfig, explicit: bool
) -> Iterator[AlleleView]:
    # Run after consumption but before the staged files are published.
    yield from items
    if explicit and stats.alleles_evaluated and stats.missing_af == stats.alleles_evaluated:
        raise VCFParseError(
            f"No measured INFO/{config.af_field} in evaluated ALTs; check --af-field (case-sensitive)."
        )


def _run(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    stats = FilterStats()
    try:
        config = _config(args)
        if not args.input.is_file():
            print(f"Error: input file not found: {args.input}", file=sys.stderr)
            return 1
        panel = _panel(args.gene_panel)
        with open_vcf_stream(args.input, strict=args.strict, af_field=config.af_field) as (
            header,
            records,
        ):
            settings = {
                "Tool": __version__,
                "Score model": SCORING_VERSION,
                "Format": header.fileformat,
                "Reference": header.reference or "unspecified",
                "AF source": config.af_field,
                "Min QUAL": config.min_qual,
                "Max AF": config.max_af,
                "Keep missing QUAL": config.keep_missing_qual,
                "Keep missing AF": config.keep_missing_af,
                "PASS only": config.pass_only,
                "Require called ALT if GT": config.exclude_hom_ref,
                "Strict": args.strict,
                "Chromosomes": ", ".join(sorted(config.chroms or ())) or "all",
                "Panel": args.gene_panel.name if args.gene_panel else "ACMG SF v3.2 subset",
                "Gene symbols": ", ".join(sorted(panel))
                if len(panel) <= 50
                else f"{len(panel)} symbols (see panel file)",
                "Safe CSV": args.safe_csv,
                "Annotations": "INFO / ANN / CSQ / GENEINFO",
            }
            filtered = filter_variants(records, config, stats)
            checked = _checked_af(filtered, stats, config, args.af_field is not None)
            pipeline = score_variants(annotate_variants(checked, panel))
            summary = write_reports(
                pipeline,
                args.csv,
                args.html,
                stats,
                args.top_n if args.html else min(args.top_n, 1),
                args.input.name.encode("utf-8", "backslashreplace").decode(),
                configuration=settings,
                safe_csv=args.safe_csv,
                protected_paths=[p for p in (args.input, args.gene_panel) if p is not None],
            )
    except VCFParseError as exc:
        print(f"VCF format error: {exc}", file=sys.stderr)
        return 2
    except UnicodeError as exc:
        print(f"Encoding error: {exc}", file=sys.stderr)
        return 2
    except (EOFError, zlib.error, gzip.BadGzipFile) as exc:
        print(f"Compressed input error in {args.input}: {exc}", file=sys.stderr)
        return 2
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    except OSError as exc:
        print(f"I/O error: {exc}", file=sys.stderr)
        return 1
    if stats.alleles_evaluated and not stats.af_field_seen:
        print(
            f"Warning: INFO/{config.af_field} absent in all records evaluated for AF.",
            file=sys.stderr,
        )
    if stats.gt_unavailable:
        print(
            f"Warning: GT unavailable in {stats.gt_unavailable} records; GT filter skipped for them.",
            file=sys.stderr,
        )
    if stats.unresolved_annotations:
        print(
            f"Warning: {stats.unresolved_annotations} passing ALTs with unresolved annotations.",
            file=sys.stderr,
        )
    print(
        f"Processed {args.input.name}: {stats.total} scanned, {stats.passed} passed, {stats.filtered_out} filtered."
    )
    print(
        f"Alleles: {stats.alleles_evaluated} evaluated for AF, {stats.missing_af} missing AF, {stats.alleles_passed} passed."
    )
    if summary.top_variants:
        top = summary.top_variants[0]
        print(f"Top variant: {top.gene or top.locus} (score={top.score:.1f}, tier={top.tier})")
    if args.csv:
        print(f"CSV report saved to:  {args.csv}")
    if args.html:
        print(f"HTML report saved to: {args.html}")
    return 0


def _terminate(signum: int, frame: FrameType | None) -> None:
    raise SystemExit(128 + signum)


def main(argv: Sequence[str] | None = None) -> int:
    try:
        if argv is not None or signal.getsignal(signal.SIGTERM) != signal.SIG_DFL:
            return _run(argv)
        old = signal.signal(signal.SIGTERM, _terminate)
        try:
            return _run(argv)
        finally:
            signal.signal(signal.SIGTERM, old)
    except KeyboardInterrupt:
        print("Interrupted.", file=sys.stderr)
        return 130
    except BrokenPipeError:
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
