# VCF Filtering & Annotation CLI

![CI](https://github.com/dkorovin55-byte/vcf-filter/actions/workflows/ci.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![Dependencies](https://img.shields.io/badge/runtime%20dependencies-0-brightgreen)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

A memory-efficient, zero-dependency Python CLI tool for streaming genomic VCF variant parsing, configurable filtering, functional annotation, deterministic prioritization, and CSV/HTML reporting.

## Key Engineering Highlights

- **Streaming Architecture (`O(N)` memory):** Reads `.vcf` and `.vcf.gz` files line by line using Python generators (`yield`) and streams filtered records directly to CSV without loading the file into RAM.
- **Bounded Top-N Selection:** Uses a `heapq` min-heap to track the highest-priority variants for the HTML summary report in a single pass.
- **Zero Heavy Dependencies:** Built exclusively on the Python standard library (`dataclasses`, `gzip`, `csv`, `heapq`, `argparse`, `html`) with full type hints and `slots=True` immutable models.
- **Edge-Case Safe:** Handles missing values (`.`), `INFO` boolean flags without `=`, indels/MNVs, and multiallelic sites (`ALT=A,T`).
- **Automated Testing & CI:** 22 `pytest` unit and integration tests running automatically via GitHub Actions across Python 3.10–3.12.

## Project Structure

```text
vcf-filter/
├── src/vcf_filter/
│   ├── models.py       # Immutable slotted dataclasses (Variant, VCFHeader)
│   ├── parser.py       # Streaming .vcf / .vcf.gz parser with format validation
│   ├── filters.py      # Configurable filtering engine + single-pass FilterStats
│   ├── annotation.py   # Variant type classification & actionable gene tagging
│   ├── scoring.py      # Deterministic 0–100 triage scoring with score breakdown
│   ├── reporting.py    # Streaming CSV writer & heapq Top-N self-contained HTML report
│   └── cli.py          # argparse CLI entry point and error handling
├── tests/              # Unit & CLI integration tests + synthetic sample.vcf fixture
├── examples/           # Demo HTML report output
└── .github/workflows/  # GitHub Actions CI pipeline
```

## Installation

```bash
git clone [https://github.com/dkorovin55-byte/vcf-filter.git](https://github.com/dkorovin55-byte/vcf-filter.git)
cd vcf-filter
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

## Usage

```bash
vcf-filter tests/fixtures/sample.vcf \
  --min-qual 30 \
  --max-af 0.01 \
  --pass-only \
  --top-n 20 \
  --csv results.csv \
  --html report.html
```

Example console output:

```text
Processed sample.vcf: 9 scanned, 4 passed, 5 filtered.
Top variant: BRCA1 (score=100.0, tier=CRITICAL)
CSV report saved to:  results.csv
HTML report saved to: report.html
```

### CLI Options

| Flag | Description | Default |
| :--- | :--- | :--- |
| `input` | Path to `.vcf` or `.vcf.gz` file | Required |
| `--min-qual FLOAT` | Minimum `QUAL` threshold | `None` |
| `--max-af FLOAT` | Maximum allele frequency (`0.0–1.0`, uses `min(AF)` for multiallelic sites) | `None` |
| `--pass-only` | Retain only records with `FILTER == PASS` | `False` |
| `--keep-missing-qual` | Keep variants with missing `QUAL` (`.`) when `--min-qual` is set | `False` |
| `--drop-missing-af` | Drop variants without `AF` in `INFO` (kept by default to preserve novel/ultra-rare candidates) | `False` |
| `--chroms CHROM [...]` | Restrict output to specific chromosomes (e.g. `--chroms chr17 chr13`) | `None` |
| `--csv PATH` | Output path for streaming CSV export | `None` |
| `--html PATH` | Output path for self-contained HTML report | `None` |
| `--top-n INT` | Number of top-scoring variants included in HTML table | `20` |

## Scoring Model

Each variant receives a reproducible priority score clamped to **`[0, 100]`** along with an itemized explanation:

| Criterion | Rule | Points |
| :--- | :--- | :---: |
| **Clinical Significance (`CLNSIG`)** | `pathogenic` / `likely_pathogenic` / `uncertain_significance` / `likely_benign` / `benign` | `+45` / `+35` / `+10` / `-10` / `-20` |
| **Predicted Impact (`IMPACT`)** | `HIGH` / `MODERATE` / `LOW` | `+25` / `+15` / `+5` |
| **Allele Frequency (`min_af`)** | `< 0.001` / `< 0.01` / `< 0.05` / missing (`AF=.`) | `+20` / `+12` / `+5` / `+5` |
| **Call Quality (`QUAL`)** | `>= 80` / `>= 50` | `+5` / `+3` |
| **Actionable Gene Panel** | Gene present in curated ACMG-aligned panel (`BRCA1`, `TP53`, `PCSK9`, etc.) | `+5` |

**Priority Tiers:** `CRITICAL` (`>= 80`), `HIGH` (`60–79.9`), `MEDIUM` (`35–59.9`), `LOW` (`< 35`).

## Performance Benchmark

Measured on a synthetic 100,000-variant VCF file (WSL2 Ubuntu, Python `tracemalloc`, full streaming pipeline including CSV + HTML Top-20 generation):

| Metric | Result |
| :--- | :--- |
| Input size | **9.09 MB** (`100,000` variants) |
| Variants passed filters | **10,000** |
| Total runtime | **1.57 s** (`~63,716 variants/sec`) |
| Peak traced Python RAM | **0.44 MB** |

## Running Tests

```bash
pytest -v
```

## Design Notes & Limitations

- `tests/fixtures/sample.vcf` is a **synthetic test fixture** crafted to cover VCF edge cases (missing values, flags, indels, multiallelic records), not a clinical ClinVar export.
- Multiallelic records are evaluated at the record level using `min(AF)`. Production clinical pipelines typically decompose multiallelic sites into biallelic records first (e.g., via `bcftools norm -m -any`).
- The 0–100 score is a deterministic **triage heuristic** for ranking candidate variants, not a clinical ACMG/AMP classification.

## License

MIT License — see [LICENSE](LICENSE) for details.