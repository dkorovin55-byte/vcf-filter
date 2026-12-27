# Changelog

## 0.3.0 · 2026-12-27

### Migration from 0.2.0

- The unit of output is now a single ALT. A record can yield several CSV rows. Use chromosome, position, reference, ALT and the original one-based `alt_index` to trace an observation. A locus alone is not a unique identifier.
- `filter_variants` now yields `AlleleView` objects. Use `view.variant` for the parent record. `annotate_variant` requires one ALT or a view. Use `annotate_variants` for streams. Top-K summaries contain flat display records. The Variant constructor accepts `raw_samples` as tab-delimited text. The `samples` property is available on demand.
- Score model 2.0 removes points for missing AF and gene-panel bonuses on resolved benign or likely benign calls. It groups equivalent compound terms. Compare rankings only within the same scoring version and configuration.
- Input requires a VCF 4.2 or 4.3 version line, consistent headers and record widths. Duplicate INFO keys and malformed allele frequencies raise an error when evaluated. Use `--strict` for pre-filter checks.
- Multiallelic scalar annotations without an ALT assignment are withheld. Reference-only records and gVCF placeholders are excluded. `--drop-missing-af` now works independently.
- VEP matching checks allele labels alongside numeric indices after splitting. Paired breakends require local sequence on exactly one side of the mate.

### Additions

- One-pass header and record API, lazy samples, read-only INFO, cached AF and GT, and checks for incomplete compressed input.
- Dynamic VEP CSQ, allele-matched SnpEff ANN, ClinVar gene and review fields, and optional replacement gene panel.
- Compact stable Top-K, run settings, separate record and allele counts, optional spreadsheet escaping and staged output with failure recovery.
- Regression, differential and package checks, plus a deterministic synthetic benchmark.
