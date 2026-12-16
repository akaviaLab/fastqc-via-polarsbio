# Plan: FastQC-equivalent QC tool built on polars-bio (tests + skeleton)

## Context

The repo is empty. The goal is a Python tool (`fastqc-pb`) that reads FASTQ and BAM through **polars-bio** and computes all FastQC modules with vectorized polars. It writes FastQC-compatible **`fastqc_data.txt`** (MultiQC can parse it) and a self-contained **HTML report**. The environment is **conda/mamba**.

**Division of work (per the user):** I write the **complete test suite** and a **code skeleton**. The skeleton has modules, dataclasses and function signatures with docstrings, and each body is `raise NotImplementedError`. The user writes the implementation. The tests are the spec, so they start red and turn green as the code lands.

polars-bio facts (v0.38.0) that shape the API:

- `pb.scan_fastq(path)` and `pb.scan_bam(path)` return LazyFrames with `name`, `sequence` and `quality_scores`. Quality is a raw ASCII string. A probe test checks this.
- `.gz` files decode on 1 partition. BGZF files with a `.gzi` index and plain files decode on many partitions.
- polars-bio has no QC functions. `.seq.mean_quality(method="arithmetic")` and `.seq.gc_content()` exist.

## Core design (what the skeleton encodes)

Every module is derived from **mergeable count tables**, built in `aggregate.py`:

| Table | Columns | Feeds |
| --- | --- | --- |
| `read_hist` | length, gc_count, n_count, mean_q → count | basic stats, per-seq quality, per-seq GC, length dist |
| `pos_qual` | position, phred → count | per-base quality, encoding |
| `pos_base` | position, base → count | per-base content, N content |
| `tile_pos_qual` | tile, position → sum_qchar, count | per-tile |
| `adapter_pos` | adapter, position → count | adapter content |
| `dup_counts` | first 100k unique seqs (truncated to 50bp when the read is longer than 50bp; FastQC 0.12.1 rule) → count, plus total reads | duplication, overrepresented |

## Skeleton (files I create; bodies are `NotImplementedError`)

```text
environment.yml        python=3.12, polars-bio>=0.38, polars, jinja2, matplotlib, pytest, pytest-cov;
                       bioconda: fastqc, multiqc (test oracle only)
pyproject.toml         package `fastqc_pb`, console script `fastqc-pb = fastqc_pb.cli:main`, pytest markers
.gitignore             tests/data/nfcore/ cache, outputs
src/fastqc_pb/
  __init__.py          __version__
  config.py            @dataclass Config(nogroup=False, threads=None, adapters_path=DEFAULT_ADAPTERS_FILE,
                       contaminants_path=DEFAULT_CONTAMINANTS_FILE, limits_path=None, dup_unique_limit=100_000, fmt="auto")
  types.py             Status = Literal["pass","warn","fail"]; @dataclass ModuleResult(name, status,
                       columns: list[str], table: pl.DataFrame, extra: dict)  # extra: e.g. "#Total Deduplicated Percentage"
  reader.py            scan_reads(path, fmt="auto") -> pl.LazyFrame   # fastq/fastq.gz/bgz/bam; BAM reverse-strand reads revcomped like FastQC
                       detect_encoding(min_char: int) -> Encoding(name: str, offset: int)
  aggregate.py         @dataclass Tables(...6 tables above..., total_reads, min_qchar, filename, ...)
                       Tables.encoding property = detect_encoding(min_qchar), Sanger if None
                       compute_tables(lf, cfg, adapters, filename, start_index=0, read_offset=0) -> Tables ; merge_tables(a, b, dup_unique_limit=100_000) -> Tables
  grouping.py          base_groups(max_len: int, nogroup: bool) -> list[tuple[int, int]]   # FastQC's exact bins
  limits.py            DEFAULT_LIMITS: dict ; load_limits(path|None) -> dict (parses the file itself)
  adapters.py          read_named_sequences(path|resource) -> list[Adapter(name, seq)] (defaults: config.DEFAULT_ADAPTERS_FILE / DEFAULT_CONTAMINANTS_FILE)
  modules/__init__.py  MODULE_ORDER (FastQC order) ; run_all(tables, cfg) -> list[ModuleResult]
  modules/{basic_stats, per_base_quality, per_tile_quality, per_seq_quality, per_base_content,
           per_seq_gc, n_content, length_dist, duplication, overrepresented, adapter_content}.py
                       each: compute(tables: Tables, cfg: Config, limits: dict) -> ModuleResult | None
                       (None = module not applicable, e.g. no tiles)
  pipeline.py          run(path, cfg) -> list[ModuleResult]
  report/fastqc_text.py  render_fastqc_data(results, version) -> str ; render_summary(results, filename) -> str
  report/html.py         render_html(results, filename) -> str
  report/output.py       write_outputs(results, path, outdir) -> OutputPaths(html, zip, data_dir)
                         # FastQC naming: {stem}_fastqc.html, {stem}_fastqc.zip containing
                         # {stem}_fastqc/{fastqc_data.txt, summary.txt, fastqc_report.html}
  cli.py               main(argv=None) -> int   # fastqc-pb FILE... -o DIR [--nogroup] [-t N] [-f fastq|bam]
                                                 # [--adapters F] [--contaminants F] [--limits F]
  data/adapters.tsv    Illumina Universal, Nextera, small RNA 3'/5', SOLiD, polyA, polyG (filled in, not a stub)
  data/contaminants.tsv  minimal list. FastQC's list is GPL-3, so it is not vendored; use --contaminants to load it
  data/limits.txt      FastQC default thresholds (filled in)
scripts/
  fetch_nfcore_data.py   downloads the nf-core test FASTQ/BAM into tests/data/nfcore/ (not a stub, the tests need it)
  make_golden.py         runs real `fastqc --extract` on all inputs and stores fastqc_data.txt under tests/golden/
```

## Test data

1. **Synthetic fixtures** (`tests/conftest.py` builds them in `tmp_path` from a small `make_fastq(records)` helper). Each has hand-computable answers:
   uniform_q40 · mixed_lengths (includes a length-0 read) · n_heavy · phred64 · illumina_tiles (one bad tile) · adapter_tail (Illumina adapter at known positions) · duplicates (known multiplicities) · overrepresented (one seq at 2%) · gc_skewed · long_reads_200bp (triggers grouping) · gzip and BGZF copies.
2. **nf-core/modules `fastqc` test inputs** (realistic SARS-CoV-2 Illumina data), from
   `https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/sarscov2/illumina/`:
   `fastq/test_1.fastq.gz`, `fastq/test_2.fastq.gz`, `fastq/test2_1.fastq.gz`, `fastq/test2_2.fastq.gz`,
   `fastq/test_interleaved.fastq.gz`, `bam/test.paired_end.sorted.bam`.
   A session fixture downloads them once into `tests/data/nfcore/`, which is gitignored. If the network is unavailable, these tests are skipped with marker `nfcore`.
3. **Golden FastQC outputs**: `tests/golden/<name>/fastqc_data.txt`, produced by `scripts/make_golden.py` with bioconda FastQC (version pinned in environment.yml) and **committed**, so tests don't need Java. Goldens cover the nf-core files and the synthetic files above that are written to `tests/data/synthetic/` and committed.

## Tests I write (complete, all red until implemented)

```text
tests/helpers/fastqc_parser.py   parse_fastqc_data(text) -> {module: ParsedModule(status, columns, rows, extras)}
                                 compare_modules(ours, golden, tol) -> list[str] diffs   (test utility, implemented)
tests/test_probe_polars_bio.py   scan_fastq/scan_bam schema: name/sequence/quality_scores are Utf8; gz+bgz readable
tests/test_reader.py             scan_reads on fastq/gz/bgz/bam; format autodetect; detect_encoding Sanger vs Illumina1.5;
                                 BAM reverse-strand revcomp
tests/test_grouping.py           base_groups vs FastQC's known bins (e.g. 75→no grouping, 150, 250, 1000); nogroup
tests/test_limits_adapters.py    defaults equal FastQC limits.txt; override file parsing; adapter/contaminant loading
tests/test_aggregate.py          each table's exact counts on tiny fixtures; merge_tables(a,b) == tables(a+b);
                                 dup_counts respects first-100k-unique and 50bp truncation (with dup_unique_limit lowered)
tests/modules/test_<module>.py   one per module (11): exact numbers on synthetic data plus the pass/warn/fail boundary
                                 at each threshold (e.g. per-base quality: median 25 vs 24.9; adapter 5%/10%;
                                 duplication 70%/50%; per-tile with no tiles → None)
tests/test_fastqc_text.py        render format: ##FastQC header, >>Module\tstatus, #column header, >>END_MODULE order;
                                 round-trips through the parser; summary.txt lines
tests/test_html.py               self-contained (no external src/href), one section per module with status,
                                 contains `<tr><td>File type</td><td>Conventional base calls</td></tr>` (nf-core assertion)
tests/test_output_cli.py         cli.main naming {stem}_fastqc.html/.zip and zip layout; multiple inputs; -o; exit codes;
                                 bad file → nonzero
tests/test_parity_golden.py      parametrized over goldens: statuses must match exactly; numeric tables within
                                 tolerances (means ±0.5, %s ±1.0; GC and duplication looser: ±2 / ±5)
tests/test_nfcore.py             mirrors the nf-core cases: single-end, paired-end, interleaved, bam, multiple
                                 (4 files → 4 reports), custom prefix. Asserts the outputs exist plus the HTML file-type row,
                                 then golden parity
tests/test_multiqc.py            (marker `multiqc`, skipped if not installed) multiqc on the output dir finds every
                                 FastQC module for every sample
```

Markers in pyproject: `nfcore`, `multiqc`, `slow`. `pytest -m "not slow"` gives a fast loop.

## Steps for this session

1. Create environment.yml, pyproject.toml, .gitignore and the package skeleton (signatures, docstrings, `NotImplementedError`). Data files and the two scripts get full content.
2. Write `tests/helpers` and all test files listed above.
3. If conda is available locally, create the env, run `fetch_nfcore_data.py` and `make_golden.py`, and commit goldens and synthetic inputs. Otherwise I leave instructions and you run the two scripts.
4. Run `pytest` to confirm that collection succeeds (no import or syntax errors) and that the tests fail with `NotImplementedError` rather than errors in the test code. The probe tests should already pass.

## Verification

- `mamba env create -f environment.yml && mamba activate fastqc-pb && pip install -e .`
- `pytest --collect-only` must be clean. `pytest` should show the expected NotImplementedError failures, and the probe and parser-helper tests should pass.
- Once you implement: `pytest` all green, `fastqc-pb tests/data/nfcore/test_1.fastq.gz -o out/ && multiqc out/`, and open `out/test_1_fastqc.html` next to FastQC's report.

## Status / notes (2026-12-01)

- Plan approved.
- **Step 1 done.** Env `fastqc-pb` is at `~/miniforge3/envs/fastqc-pb`: python 3.12, polars 2.1.0, polars-bio 0.38.0 (pip; conda tops out at 0.36.2), FastQC 0.12.1, MultiQC 1.35, htslib/samtools, pysam. The package is installed editable. `.vscode/settings.json` points at that interpreter. Skeleton, data files and both scripts are written. nf-core data is fetched and the 6 nf-core goldens are in `tests/golden/`.
- Findings checked against FastQC 0.12.1 (javap plus runs on toy inputs). The docstrings encode all of them:
  - Grouping is **linear** (`makeLinearBaseGroups`/`getLinearInterval`), not exponential. Matches real output at 76/150/151/250/301/1000bp.
  - Encoding: min char < 64 is Sanger; == 65 is "Illumina 1.3"; 64 or 66..126 is "Illumina 1.5".
  - Thresholds: per-seq quality uses mode `<=`; per-base quality and duplication use strict `<`; everything else uses strict `>`. Sequence length fails only on a length-0 read.
  - Duplication writes only "Percentage of total", 16 levels ending `>10k+`. Per tile is omitted when there are no tiles. Adapter positions run 1..(max_len − 11), grouped.
  - Output stem: suffixes are stripped once each, in a fixed order. FastQC cannot read `.bgz`, so the BGZF fixture must be named `*.fastq.gz`.
  - Quality tables store raw ASCII codes; the encoding is applied at module time, which keeps `merge_tables` exact.
- **polars-bio 0.38 ships `pb.fastqc()`**: FASTQ only, 12 modules as LazyFrames, no grouping or text/HTML output. Decision: keep our own engine and use `pb.fastqc` as a **second test oracle** where the modules overlap (add this in step 2).
- Limits and adapter list are identical to FastQC's `Configuration/` files. The adapter list is the 0.12.1 one, without SOLiD.
- **Step 2 done** (steps 3 and 4 too: the env, nf-core data and all goldens exist). 657 tests: 15 pass now (polars-bio probe and test helpers); every other test fails with `NotImplementedError`. Fast loop: `pytest -m "not slow and not merge"`.
  - Helpers (`tests/helpers/`): FASTQ/BAM I/O, a pure-Python **reference `Tables` builder** (module tests use it, so they don't depend on `compute_tables`; `test_aggregate.py` compares `compute_tables` against it), the fixture definitions (`synthetic.py`, written by `scripts/make_synthetic.py`), and a `fastqc_data.txt` parser/comparator with tolerances.
  - 14 synthetic fixtures plus 6 nf-core inputs, each with a FastQC golden. `test_modules_golden.py` checks every module on every synthetic fixture; `test_parity_golden.py` checks the whole pipeline.
  - `test_pb_oracle.py` compares against `pb.fastqc` only where it agrees with FastQC. All of its disagreements are in `docs/pb_fastqc_vs_fastqc.md`.
- Spec corrections found during step 2 (checked against FastQC; docstrings updated):
  - Percentiles are NaN when a position has ≤ 100 bases. The mean needs ≥ 1 base.
  - BAM: **all** records are kept (secondary and supplementary too); reverse-strand reads are revcomped.
  - Duplicate/overrepresented key: first 50bp when the read is **longer than 50bp** (not 75).
  - Total Bases is truncated, not rounded. Length-distribution binning, the GC model (weights don't sum to 1) and the empty-overrepresented rendering are spelled out.
  - Adapter Content with every read shorter than the adapters: no rows and status `warn`.
  - Fixtures must contain a quality character below 64; otherwise FastQC picks Illumina 1.3/1.5.
  - **Tiles**: taken from the full header (name + description, so `READ_COLUMNS` now includes `description`) and parsed as int. The split position is fixed by the first sampled read; any unparseable sampled read disables the module. Empty-quality reads are skipped before the sampling index. A bin's tile value averages that tile's per-position means and is 0.0 where the tile has no data. `Tables` gained `tile_split_position` and `tiles_disabled`.
- Next: implementation (the user). A sensible order: `limits`/`adapters`/`grouping` → `reader` → `aggregate.compute_tables` → modules → `report/*` → `pipeline`/`cli`. `merge_tables` can wait.
- Native Windows doesn't work as the environment: bioconda has no win-64 builds, so `fastqc` and `multiqc` can't be installed there, and the machine has no conda, Java or Python. Work continues in **WSL** (Linux), where `mamba env create -f environment.yml` should work.
