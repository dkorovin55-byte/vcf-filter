# vcf-filter

[![CI](https://github.com/dkorovin55-byte/vcf-filter/actions/workflows/ci.yml/badge.svg)](https://github.com/dkorovin55-byte/vcf-filter/actions/workflows/ci.yml)

**v0.3.1 · Python 3.10+ · MIT · zero runtime dependencies**

Stream VCF 4.2/4.3 files, filter individual alternate alleles, extract existing SnpEff, VEP and ClinVar annotations, and produce a CSV plus a self-contained HTML shortlist. Designed for learning, exploration and reproducible triage. Scores have no clinical validation.

**One result per ALT.** Consider `ALT=G,T`, `AF=0.7,0.0001` and `GT=0/1` in a single sample. With `--max-af 0.01 --exclude-hom-ref` neither ALT passes. G is common and T has no carrier. This example assumes the original allele assignments are intact.

See [migration notes](CHANGELOG.md) for changes since 0.2.0 and [the sample report](examples/demo_report.html) for a local HTML example.

## Quick start

From a source archive, start inside the extracted project. To clone the repository first, use `git clone https://github.com/dkorovin55-byte/vcf-filter.git` and `cd vcf-filter`.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
vcf-filter --version
vcf-filter tests/fixtures/sample.vcf --strict --min-qual 30 --max-af 0.01 \
  --pass-only --csv results.csv --html report.html
~~~

~~~text
Processed sample.vcf: 9 scanned, 4 passed, 5 filtered.
Alleles: 7 evaluated for AF, 1 missing AF, 4 passed.
Top variant: BRCA1 (score=100.0, tier=CRITICAL)
CSV report saved to:  results.csv
HTML report saved to: report.html
~~~

Try the second fixture to see ANN, CSQ and carrier filtering together.

~~~bash
vcf-filter tests/fixtures/effects.vcf --exclude-hom-ref --strict --csv effects.csv
~~~

At 1:889455 the sample carries ALT 2 (T). Its effect is MODERATE. The HIGH annotation on ALT 1 is excluded. The second record illustrates VEP's CSQ format. The annotation examples are shortened adaptations of the [SnpEff](https://pcingola.github.io/SnpEff/snpeff/inputoutput/) and [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/vep_formats.html) documentation. Frequencies and genotypes are synthetic. Neither fixture represents a patient.

## CLI

Pass an input path before options, especially `--chroms`. Without output paths the CLI prints counts and, when enabled, the best candidate.

| Option | Default | Meaning |
|---|---|---|
| `--chroms CHROM ...` | all | Exact, case-sensitive set membership |
| `--pass-only` | off | Require FILTER exactly PASS |
| `--min-qual FLOAT` | unset | Inclusive finite, non-negative QUAL threshold |
| `--keep-missing-qual` | off | Keep missing QUAL when the threshold is set |
| `--exclude-hom-ref` | off | Require at least one called copy of this ALT across the samples if GT is available |
| `--af-field KEY` | AF | Use this INFO key for filtering and scoring, e.g. gnomAD_AF |
| `--max-af FLOAT` | unset | Inclusive per-ALT upper bound between 0 and 1 |
| `--drop-missing-af` | off | Drop missing frequencies even without a threshold |
| `--strict` | off | Validate supported INFO and FORMAT fields, GT and AF on all rows, record line endings and BGZF block boundaries |
| `--gene-panel PATH` | 18-gene subset | Replace the panel with one symbol per line. Blank lines and # comments are ignored |
| `--csv PATH` | unset | Write every passing ALT in input order |
| `--safe-csv` | off | Prefix possible formulas with an apostrophe, changing exported text |
| `--html PATH` | unset | Write run settings, counts and a ranked table |
| `--top-n K` | 20 | Limit HTML results. Zero disables ranking output and the CLI's top hit |
| `--version` | | Print the version and exit |

Exit status is 0 on success, 1 for I/O failures, 2 for bad options, data, encoding or compression, and 130 on Ctrl+C. Warnings go to stderr.

**Choosing a frequency source.** An explicit `--af-field` (including `--af-field AF`) requires at least one numeric value across ALTs reaching the frequency check. If all are missing, the CLI exits 2 before publishing either report. Zero evaluated ALTs do not trigger the check. Individual missing values still pass unless `--drop-missing-af` is set. Omitting `--af-field` keeps the default AF policy and warns if the key is absent throughout. The Python filter iterator applies the per-ALT policy only.

## Data contracts

- The parser opens one regular UTF-8 file. Gzip is detected by magic bytes. The BGZF BC extra field triggers a check for the final 28-byte marker. A missing marker stops both modes, including for older markerless BGZF files. Strict mode also walks advertised BSIZE offsets before decompression. All modes read the data stream sequentially. Plain gzip has no equivalent marker to detect loss of an entire trailing member. No index is required.
- Structural checks include the initial version line, mandatory columns, unique sample names, record width, POS including 0, basic allele syntax and non-negative finite QUAL. INFO/FORMAT declarations accept quoted descriptions containing commas.
- By default CHROM, FILTER and QUAL run before optional GT and lazy INFO. Bad values in skipped fields can remain unread. Strict mode checks all rows, duplicate INFO keys, GT indices, declared scalar types and fixed/A/R cardinalities. This is a defined subset of [VCF 4.2](https://samtools.github.io/hts-specs/VCFv4.2.pdf) and [4.3](https://samtools.github.io/hts-specs/VCFv4.3.pdf). It does not validate reference sequence, sorting, Number=G permutations, every reserved field or breakend mate consistency. Strict mode requires LF or CRLF after each data row, limits declared Integer to ten digits in the range -2147483640 through 2147483647 and bounds declared Float magnitude at 3.4028235e38. Non-finite values and padded GT indices are outside this profile. Trailing FORMAT values may be omitted. Empty fields and duplicate ALT, ID or FILTER entries are rejected.
- `GT` must come first if present. Both separators and arbitrary ploidy are supported. With carrier filtering, `./1` supports ALT 1, while `0/.`, `./.` and `0/0` provide no ALT evidence. Absent GT preserves candidates with a warning. GT status in CSV is `unchecked` if the filter was disabled. No sample-level depth or genotype quality threshold is applied.
- Missing ALT and gVCF placeholders `<NON_REF>` and `<*>` are skipped. A spanning deletion `*` is retained as SPANNING_DEL. Point substitutions, length changes, equal-length substitutions, symbolic ALT and breakends use representation-based labels. No left alignment, VCF rewriting or reference-block expansion is performed.
- If declared, INFO/AF must be Number=A and Type=Float. AF must supply one numeric value per ALT, with positional dots preserved. A single dot or absent key denotes missing frequencies. A custom scalar frequency is accepted only for one ALT. AF may represent a cohort rather than a population. Select the intended source explicitly.
- The CSV column `min_af` retains its legacy name and now contains the selected ALT's frequency, serialized with round-trip precision. The one-based `alt_index` uses the original ALT order. Filter counts record each rejected record's first failure. An input record passes if any ALT passes. Alleles evaluated for AF exclude those already rejected by genotype.
- Declared Number=A and R annotations are indexed by ALT. Unassigned site-level GENE, IMPACT, GENEINFO, CLNSIG and CLNREVSTAT are withheld when more than one non-placeholder ALT is present. INFO delimiters are split before one-pass decoding of VCF 4.3 reserved escapes in supported display fields. Raw INFO remains encoded.
- An explicit GENE/IMPACT pair wins. Otherwise a single gene, including an unambiguous GENEINFO symbol, constrains transcript selection. ANN matches literal ALT. Sequence comparisons ignore case. CSQ supports literal, shared first-base removal across the site and pairwise minimal labels. CSQ reads the header's Format list. When both Allele and ALLELE_NUM are present they must agree with the literal or trimmed ALT. Without a number the allele must match uniquely. Conflicting labels, inconsistent row widths or a mix of numbered and unnumbered rows can suppress CSQ evidence for the site. If a split record retains multiple original CSQ indices, only a unique literal match without competing trimmed matches is used. Index-only schemas cannot detect stale single indices. When only a single stale label survives and fits the new allele, origin cannot always be recovered. For best results split before annotation. Use VEP's `--allele_number` with minimized alleles. The highest recognized impact wins, then a named gene, then input order with ANN before CSQ. No canonical-transcript or disease-specific selection is attempted. Review unresolved rows and source fields.
- Clinical inputs are top-level INFO/CLNSIG and INFO/CLNREVSTAT. Nested CSQ clinical fields are ignored. A multi-gene or discordant GENEINFO suppresses these clinical fields and marks the result unresolved. An unresolved result may still score on the remaining evidence.
- Reports use temporary files beside their destinations. Inputs, gene panels, hard links and output aliases are protected, and symlink destinations are rejected. Each rename is atomic on a supporting filesystem. An existing CSV is backed up by hard link or a temporary copy if needed. Failure or interruption before the second rename triggers CSV recovery. New POSIX outputs start private. Replacements retain ordinary permission bits, with no ownership or ACL guarantee. Python callers replacing existing files must supply `protected_paths=[input_path, ...]` to `write_reports`. A process crash or concurrent writer can still leave a mismatched pair. Keep reports in a trusted directory. Spreadsheet import rules vary, so treat untrusted data as text even with `--safe-csv`.

## Triage model 2.1

Add the following contributions and clamp to 0–100. QUAL, FILTER and GT affect eligibility only. For score ties the earlier input record wins, followed by original ALT order.

| Evidence | Points |
|---|---|
| Pathogenic / pathogenic plus likely pathogenic / likely pathogenic | +45 / +40 / +35 |
| Uncertain significance / conflict | +10 |
| Likely benign / benign plus likely benign / benign | −10 / −15 / −20 |
| HIGH / MODERATE / LOW / MODIFIER | +25 / +15 / +5 / 0 |
| AF below 0.001 / 0.01 / 0.05, first match | +20 / +12 / +5 |
| Missing AF or AF at least 0.05 | 0 |
| Panel membership unless the resolved clinical contribution is negative | +10 |

Clinical terms are normalized and split on slash, pipe and comma. Explicit conflicts and a mix of benign and pathogenic terms resolve to +10. Otherwise recognized pathogenic or benign combinations take precedence over uncertainty. Unrecognized terms, including drug_response and unsupported low-penetrance labels, add no points. CLNREVSTAT is displayed only. The default panel is a subset of [ACMG SF v3.2, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10524344/). Gene membership alone says nothing about reportability. CRITICAL (≥80), HIGH (≥60), MEDIUM (≥35) and LOW (<35) label review priority only.

## Performance

Run `python benchmarks/run.py --wide` with about 1.1 GB of free temporary space. Use `--wide --trace` separately for Python allocation peaks, `--wide --no-gt` to omit GT filtering or `--wide --mixed` for GT:DP (allow 2 GB). The generator is deterministic and uses no randomness. Each case runs in a fresh child process. Timing includes the CLI pipeline, CSV and HTML, excluding generation and interpreter startup.

One pair of runs on Windows, CPython 3.14.6, v0.3.1 during development. Seconds come from the untraced run. The final column shows tracemalloc peaks from the second run. Process peak RSS is available only on Linux. Results depend on hardware, input and workload.

| Records | Samples | INFO fields | K | Passed | Seconds | Traced peak, MiB |
|---:|---:|---:|---:|---:|---:|---:|
| 100,000 | 0 | 5 | 20 | 10,000 | 0.911 | 0.622 |
| 100,000 | 0 | 30 | 20 | 10,000 | 1.211 | 1.575 |
| 1,000,000 | 0 | 5 | 20 | 100,000 | 8.664 | 1.564 |
| 25,000 | 10,000 | 5 | 0 | 25,000 | 8.341 | 2.229 |
| 25,000 | 10,000 | 5 | 20 | 25,000 | 8.452 | 2.238 |
| 25,000 | 10,000 | 5 | 200 | 25,000 | 8.557 | 2.366 |

In narrow cases 90% fail QUAL. Wide cases use 1,002,098,238 bytes, GT-only samples, a long run of reference calls and one carrier at the end. All passing scores tie. The benchmark exercises sample scanning and heap retention, with few heap updates. Mixed FORMAT and large transcript sets may cost substantially more.

The pipeline holds the header, working record, counters and at most K display projections. Neither raw samples nor INFO dictionaries are retained in the heap. Memory depends on header size, record width, configuration and rendered HTML. With those sizes bounded it is independent of record count. For M passing alleles and K positive, heap selection costs O(M log(K + 1)) in the worst case, followed by sorting at most K results. CSV-only CLI runs retain at most one top hit. The streaming annotator indexes transcripts once per consecutive group of views of the same record. Memory includes all such effects for the current site. Calling the single-allele API repeatedly rebuilds the index.

## Development

~~~bash
python -m pip install -c constraints-dev.txt -e ".[dev,oracle]"
ruff check .
ruff format --check .
mypy --strict src tests benchmarks
coverage run -m pytest -q
coverage report -m
python -m build
~~~

Use Python 3.12 on Linux to reproduce the quality job. The optional oracle extra brings in pysam's bcftools for six cases covering ALT, frequency, missing slots, placeholders, carrier selection and CSQ scoring across split records. The CSQ labels are synthetic. These tests do not run VEP. These tests skip without it. The runtime package uses only the standard library. CI targets Linux on Python 3.10–3.14 plus Windows and macOS on 3.12, checks coverage and compares the demo generated from a clean wheel installation.

[MIT license](LICENSE)
