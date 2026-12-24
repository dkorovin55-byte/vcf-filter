# VCF Filtering & Annotation CLI

![CI](https://github.com/dkorovin55-byte/vcf-filter/actions/workflows/ci.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![Dependencies](https://img.shields.io/badge/runtime%20dependencies-0-brightgreen)
![License](https://img.shields.io/badge/license-MIT-lightgrey)

A memory-efficient, zero-dependency Python CLI tool for streaming genomic VCF variant parsing, configurable filtering, functional annotation, deterministic prioritization, and CSV/HTML reporting.

## Key Engineering Highlights

- **Streaming Architecture (`O(K)` memory):** Reads `.vcf`, `.vcf.gz`, and `.vcf.bgz` files (detected via gzip magic bytes `\x1f\x8b`) line by line using Python generators (`yield`) and streams filtered records directly to CSV via `csv.writer` without loading the file into RAM (`O(1)` memory relative to input size `N`).
- **Lazy `INFO` Parsing:** Defers parsing the `INFO` dictionary until a record survives cheap `CHROM`, `FILTER`, `QUAL`, and genotype (`GT`) checks.
- **Bounded Top-K Selection:** Maintains a `heapq` min-heap in `O(N log K)` time and `O(K)` space (`K = --top-n`) with deterministic input-order tie-breaking for the HTML report.
- **Zero Runtime Dependencies:** Built exclusively on the Python standard library (`dataclasses`, `gzip`, `csv`, `heapq`, `argparse`, `html`) with `slots=True` immutable models and full type hints.
- **Bioinformatics & Edge-Case Hardening:** Supports SnpEff `INFO/ANN` fallback, compound ClinVar `CLNSIG` values, customizable population frequency fields (`--af-field`), hom-ref genotype exclusion (`--exclude-hom-ref`), VCF 4.2/4.3 symbolic alleles (`*`, `<DEL>`, `BND`), strict `NaN`/`inf` rejection, and XSS-safe HTML escaping.
- **Automated Testing & CI:** 35 `pytest` unit and integration tests running automatically via GitHub Actions across Python 3.10–3.12.

## Project Structure

```text
vcf-filter/
├── src/vcf_filter/
│   ├── models.py       # Immutable slotted dataclasses with lazy INFO & GT helpers
│   ├── parser.py       # Streaming .vcf / .vcf.gz / .vcf.bgz parser with format & NaN guards
│   ├── filters.py      # O(1) chrom lookup, AF-field, GT & QC filtering + FilterStats
│   ├── annotation.py   # VCF 4.3 allele typing, SnpEff ANN parser & ACMG SF v3.2 panel
│   ├── scoring.py      # Deterministic 0–100 biological triage score + compound CLNSIG
│   ├── reporting.py    # Streaming csv.writer & heapq Top-K self-contained HTML report
│   └── cli.py          # argparse CLI entry point and structured error handling
├── tests/              # 35 unit & CLI integration tests + synthetic sample.vcf fixture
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

Example with a compressed cohort VCF using gnomAD allele frequencies and excluding `0/0` / `./.` genotypes:

```bash
vcf-filter cohort.vcf.bgz \
  --min-qual 30 \
  --max-af 0.01 \
  --af-field gnomAD_AF \
  --pass-only \
  --exclude-hom-ref \
  --csv cohort_filtered.csv \
  --html cohort_report.html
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
| `input` | Path to `.vcf`, `.vcf.gz`, or `.vcf.bgz` file | Required |
| `--min-qual FLOAT` | Minimum `QUAL` threshold (rejects negative/`NaN`/`inf` values) | `None` |
| `--max-af FLOAT` | Maximum allele frequency (`0.0–1.0`, uses `min` for multiallelic sites) | `None` |
| `--af-field KEY` | `INFO` key used for allele frequency (e.g. `gnomAD_AF`, `AF_popmax`) | `AF` |
| `--pass-only` | Retain only records with `FILTER == PASS` | `False` |
| `--exclude-hom-ref` | Drop records where all sample genotypes (`GT`) are `0/0` or `./.` | `False` |
| `--keep-missing-qual` | Keep variants with missing `QUAL` (`.`) when `--min-qual` is set | `False` |
| `--drop-missing-af` | Drop variants without `--af-field` in `INFO` (kept by default to preserve novel/ultra-rare candidates) | `False` |
| `--chroms CHROM [...]` | Restrict output to specific chromosomes (`O(1)` lookup via `frozenset`) | `None` |
| `--csv PATH` | Output path for streaming CSV export | `None` |
| `--html PATH` | Output path for self-contained HTML report | `None` |
| `--top-n INT` | Number of top-scoring variants shown in HTML table (`0` disables table) | `20` |
| `--version` | Show CLI version and exit | — |

## Scoring Model

Technical QC metrics (`QUAL`, `FILTER`, `GT`) are enforced during filtering, while prioritization uses a reproducible **`[0, 100]`** biological triage score with an itemized breakdown:

| Criterion | Rule | Points |
| :--- | :--- | :---: |
| **Clinical Significance (`CLNSIG`)** | `pathogenic` / `pathogenic/likely_pathogenic` / `likely_pathogenic` / `uncertain_significance` or `conflicting_*` / `likely_benign` / `benign/likely_benign` / `benign` | `+45` / `+40` / `+35` / `+10` / `-10` / `-15` / `-20` |
| **Predicted Impact (`IMPACT` / SnpEff `ANN`)** | `HIGH` / `MODERATE` / `LOW` / `MODIFIER` | `+25` / `+15` / `+5` / `0` |
| **Allele Frequency (`min_af`)** | `< 0.001` / `< 0.01` / `< 0.05` / missing | `+20` / `+12` / `+5` / `+5` |
| **Actionable Gene Panel** | Gene in curated **ACMG SF v3.2** subset (`BRCA1`, `BRCA2`, `TP53`, `PCSK9`, `LDLR`, `MLH1`, `MSH2`, etc.) | `+10` |

**Priority Tiers:** `CRITICAL` (`>= 80`), `HIGH` (`60–79.9`), `MEDIUM` (`35–59.9`), `LOW` (`< 35`).

## Performance Benchmark

Measured on synthetic 100,000-variant VCF files (WSL2 Ubuntu, Python `tracemalloc`, full streaming pipeline with `--min-qual 30 --max-af 0.01 --pass-only`, CSV export, and Top-20 HTML generation):

| Scenario | Input Size | Passed / Scanned | Runtime | Throughput | Peak Traced RAM |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Compact INFO** (5 fields) | 9.09 MB | 10,000 / 100,000 | **1.51 s** | ~66,345 var/s | **0.44 MB** |
| **Heavy INFO** (30 fields) | 59.82 MB | 10,000 / 100,000 | **2.97 s** | ~33,697 var/s | **0.52 MB** |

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