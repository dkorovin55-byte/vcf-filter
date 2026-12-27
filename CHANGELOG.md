# Changelog

## 0.3.1 · 2026-12-27

### Changes affecting results

- Match VEP anchor-trimmed and minimal indels. Withhold ambiguous CSQ assignments after splitting and flag unresolved effects. Index ANN and CSQ once per consecutive site in the streaming pipeline.
- Model 2.1 decodes VCF 4.3 CLNSIG escapes, normalizes compound terms and excludes unsupported low-penetrance terms. Multi-gene or discordant GENEINFO suppresses clinical evidence. The point table is unchanged. Recompute scores before comparing runs.
- Allow scalar annotations beside a single real ALT and gVCF placeholders. Keep the original indices for AF, GT and Number=A/R fields.

### Migration and reliability

- Explicit `--af-field` fails before publication if every evaluated frequency is missing. The default still permits missing AF.
- Require the BGZF EOF marker by default. Strict mode checks block boundaries, record terminators and declared numeric ranges. Reject duplicate alleles, invalid ID and FILTER lists, malformed declarations, padded GT indices and empty fields.
- Protect existing reports in the Python API by requiring `protected_paths` on replacement. Preserve POSIX permission bits, support a copy fallback and attempt rollback on interruption between renames. Two files still cannot be committed atomically.
- Reject bare strings for FilterConfig.chroms, normalize negative zero and ship py.typed. Include AF and GT counts and CSV settings in HTML.
- Extend regression and bcftools comparisons, test multiple operating systems and separate benchmark timing from traced allocations. Linux also reports process peak RSS.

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
