from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from vcf_filter import __version__
from vcf_filter.annotation import annotate_variants
from vcf_filter.filters import FilterConfig, FilterStats, filter_variants
from vcf_filter.parser import VCFParseError, iter_variants
from vcf_filter.reporting import write_reports
from vcf_filter.scoring import score_variants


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
        help="Maximum allele frequency (0.0 to 1.0) allowed (uses min AF for multiallelic sites).",
    )
    parser.add_argument(
        "--af-field",
        type=str,
        default="AF",
        help="INFO key containing allele frequency (default: AF; e.g. gnomAD_AF, AF_popmax).",
    )
    parser.add_argument(
        "--pass-only",
        action="store_true",
        help="Keep only variants with FILTER == PASS.",
    )
    parser.add_argument(
        "--exclude-hom-ref",
        action="store_true",
        help="Exclude records where all sample genotypes are 0/0 or missing (./.).",
    )
    parser.add_argument(
        "--keep-missing-qual",
        action="store_true",
        help="Keep variants with missing QUAL ('.') even when --min-qual is set.",
    )
    parser.add_argument(
        "--drop-missing-af",
        action="store_true",
        help="Drop variants without AF in INFO when --max-af is set (kept by default).",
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
    return parser


def _validate_args(args: argparse.Namespace) -> None:
    if args.min_qual is not None and args.min_qual < 0:
        raise ValueError("--min-qual must be >= 0.")
    if args.max_af is not None and not (0.0 <= args.max_af <= 1.0):
        raise ValueError("--max-af must be between 0.0 and 1.0.")
    if not args.af_field.strip():
        raise ValueError("--af-field cannot be empty.")
    if args.top_n < 0:
        raise ValueError("--top-n must be >= 0.")


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        _validate_args(args)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    if not args.input.is_file():
        print(f"Error: input file not found: {args.input}", file=sys.stderr)
        return 1

    af_field = args.af_field.strip()
    config = FilterConfig(
        min_qual=args.min_qual,
        max_af=args.max_af,
        af_field=af_field,
        pass_only=args.pass_only,
        keep_missing_qual=args.keep_missing_qual,
        keep_missing_af=not args.drop_missing_af,
        exclude_hom_ref=args.exclude_hom_ref,
        chroms=frozenset(args.chroms) if args.chroms else None,
    )
    stats = FilterStats()

    try:
        pipeline = score_variants(
            annotate_variants(
                filter_variants(iter_variants(args.input), config, stats=stats),
                af_field=af_field,
            )
        )
        summary = write_reports(
            pipeline,
            csv_path=args.csv,
            html_path=args.html,
            filter_stats=stats,
            top_n=args.top_n,
            input_name=args.input.name,
        )
    except VCFParseError as exc:
        print(f"VCF format error: {exc}", file=sys.stderr)
        return 2
    except UnicodeDecodeError as exc:
        print(f"Encoding error: input file is not valid UTF-8 ({exc})", file=sys.stderr)
        return 2
    except OSError as exc:
        print(f"I/O error: {exc}", file=sys.stderr)
        return 1

    print(
        f"Processed {args.input.name}: {stats.total} scanned, "
        f"{stats.passed} passed, {stats.filtered_out} filtered."
    )
    if summary.top_variants:
        top = summary.top_variants[0]
        gene = top.annotated.gene or f"{top.annotated.variant.chrom}:{top.annotated.variant.pos}"
        print(f"Top variant: {gene} (score={top.score:.1f}, tier={top.tier})")
    if args.csv:
        print(f"CSV report saved to:  {args.csv}")
    if args.html:
        print(f"HTML report saved to: {args.html}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())