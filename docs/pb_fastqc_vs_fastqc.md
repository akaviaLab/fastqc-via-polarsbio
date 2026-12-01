# Where `pb.fastqc` disagrees with FastQC

**Versions:** polars-bio 0.38.0 (`pb.fastqc`), FastQC 0.12.1 (bioconda). Checked 2026-12-01.

`pb.fastqc(path)` is polars-bio's built-in FastQC re-implementation. This project uses it
only as a second test oracle (`tests/test_pb_oracle.py`), and only for the values listed under
[Where they agree](#where-they-agree). Everything below is a case where its output or status
differs from real FastQC on the same file.

## How this was checked

- **Inputs:** every FASTQ file that has FastQC output:
  - the 12 synthetic fixtures (`tests/data/synthetic/`);
  - the 5 nf-core FASTQ files (`tests/data/nfcore/`);
  - about 20 small edge-case files built while checking FastQC (lengths 0–1999bp, GC spikes,
    phred64, 3-read files).
- **Comparison:** each `pb.fastqc` module against FastQC's `fastqc_data.txt` and `summary.txt`.
  Where FastQC groups positions, `pb`'s per-position values were binned the same way first,
  so that missing grouping (item 1) doesn't show up as a value difference.
- **Implementation:** the computation is in polars-bio's compiled Rust extension
  (`polars_bio.abi3.so`), which ships without its source. `polars_bio/fastqc_op.py` only
  reshapes the extension's "tidy" output into per-module LazyFrames. So the code below is:
  - code that **calls** `pb.fastqc` and reproduces each case;
  - **wrapper source** from `fastqc_op.py`, where the wrapper itself causes the difference.
- **Causes:** the "Cause" lines describe what `pb` does as shown by its output, not by
  reading its source.

Every snippet runs from the repository root in the `fastqc-pb` env. The FastQC numbers quoted
come from running `fastqc` 0.12.1 on the same input.

## Summary

| # | Area | `pb.fastqc` | FastQC 0.12.1 | Changes statuses? |
| --- | ------ | ------------- | --------------- | ------------------- |
| 1 | Position grouping | never groups; `group=` is a no-op | groups reads > 75bp into bins | yes |
| 2 | Quality percentiles | first score with cumulative count ≥ `ceil(n·p/100)` | ≥ `floor(n·p/100)` | yes |
| 3 | Positions with ≤ 100 bases | real percentiles | `NaN` (and skipped for status) | yes |
| 4 | Quality encoding | always Phred+33 | detects Sanger / Illumina 1.3 / 1.5 | yes |
| 5 | Duplicate/overrepresented key | first 50bp only if read > **75**bp | first 50bp if read > **50**bp | yes |
| 6 | Sequence Length Distribution | exact lengths, non-zero only | binned, empty bins included | no |
| 7 | Kmer Content | computed and reported | disabled by default (not in report) | n/a |
| 8 | Per tile: no tile info / missing cells | reported (`PASS`, empty table); no rows where a tile has no data | module omitted; every tile × bin, empty cells = `0 − average` | yes (missing cells) |
| 9 | Total Deduplicated Percentage | computed, but not returned by `.dup_levels` | reported | no |
| 10 | BAM input | error | supported | n/a |
| 11 | Output shape | different names/formats (see below) | `fastqc_data.txt` format | no |

---

## 1. No position grouping

FastQC groups positions into bins for reads longer than 75bp (e.g. `10-14`, `15-19`, … for
150bp reads; see `fastqc_pb.grouping`). `pb.fastqc` always returns one row per position, in
per-base quality, base content, N content, adapter content and per-tile quality.

The `group` parameter is accepted but does nothing. This is the wrapper's own code
(`polars_bio/fastqc_op.py`):

```python
        if not group:
            warnings.warn(
                "group=False (FastQC --nogroup) is not yet implemented; all Phase 1 "
                "modules are computed as if group=True. The parameter is reserved for "
                "future position-binning support and currently has no effect.",
                UserWarning,
                stacklevel=2,
            )
```

Despite the warning's wording, the output is always **ungrouped**, i.e. what FastQC produces
with `--nogroup`.

```python
import polars_bio as pb

qc = pb.fastqc("tests/data/synthetic/long_reads_200bp.fastq")
print(qc.per_base_quality.collect().height)   # 200 rows; FastQC: 48 bins
```

**Status consequence.** Binning averages positions, which smooths out noise. Without it, a
status can tip over a threshold:

```python
import polars_bio as pb

qc = pb.fastqc("tests/data/synthetic/gc_skewed.fastq")   # 400 x 100bp
c = qc.per_base_content.collect()
print(max(max(abs(r["G"] - r["C"]), abs(r["A"] - r["T"])) for r in c.iter_rows(named=True)))
# 10.75 -> pb status WARN (warn threshold: > 10)
# FastQC: largest difference over its 55 bins is 7.62 -> PASS
```

Seen on: `gc_skewed`, `long_reads_200bp`, all five nf-core FASTQ files, and the long edge-case
files.

## 2. Quality percentiles use a different rank

For each position, FastQC's `QualityCount.getPercentile` walks the scores upwards and returns
the first one where the cumulative count is ≥ `floor(n * p / 100)` (integer arithmetic).
`pb.fastqc` uses ≥ `ceil(n * p / 100)`. That rule fits all six count mixes tested. When
`n * p / 100` isn't a whole number and the cumulative count lands exactly on its floor, the
two give different scores.

```python
from pathlib import Path
import polars_bio as pb

# one 1bp read per line: 50 x Q20 ('5') then 51 x Q40 ('I'); n = 101
quals = ["5"] * 50 + ["I"] * 51
Path("pct.fq").write_text("".join(f"@r{i}\nA\n+\n{q}\n" for i, q in enumerate(quals)))

print(pb.fastqc("pct.fq").per_base_quality.collect())
# pb:     median 40.0, q1 20.0, q3 40.0, p10 20.0, p90 40.0   status PASS
# FastQC: median 20.0, q1 20.0, q3 40.0, p10 20.0, p90 40.0   status WARN (median 20 < 25)
```

For the median here, FastQC's threshold is `101*50//100 = 50` and 50 bases are ≤ Q20, so it
answers 20. `pb`'s threshold is `ceil(50.5) = 51`, so it answers 40.

The other mixes tested (`n20`, `n40` → `pb` vs FastQC):

| Q20 / Q40 counts | median | q1 | q3 |
| --- | --- | --- | --- |
| 50 / 51 | 40 vs **20** | 20 vs 20 | 40 vs 40 |
| 25 / 76 | 40 vs 40 | 40 vs **20** | 40 vs 40 |
| 1 / 1 | 20 vs 20 | 20 vs 20 | 40 vs **20** |

On real data this shifts single positions by about one quality step: `mixed_lengths` position 8
median 29 vs 28; `long_reads_200bp` bin `20-24` lower quartile 34.2 vs 34.0;
`test_interleaved` bin `120-124` median 36.0 vs 35.2.

## 3. No `NaN` for positions with ≤ 100 bases

FastQC 0.12.1 computes a position's percentiles only when it has **more than 100** bases
(`PerBaseQualityScores.getPercentile`, checked with `javap`). Otherwise it writes `NaN`, and
`NaN` values are skipped when the status is decided. `pb.fastqc` always computes them.

```python
from pathlib import Path
import polars_bio as pb

Path("zero.fq").write_text(
    "@a\nACGTACGTAC\n+\n?????#????\n"   # Q30 except Q2 at position 6
    "@empty\n\n+\n\n"
    "@b\nACGTA\n+\n?????\n"
)
qc = pb.fastqc("zero.fq")
print(qc.per_base_quality.collect().row(5))  # (6, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0)
print(dict(qc.summary().collect().iter_rows())["per_base_quality"])  # FAIL
# FastQC: every percentile is NaN (3 reads), so per base quality is PASS
```

The same effect at the tail of variable-length data:

```python
import polars_bio as pb

qc = pb.fastqc("tests/data/synthetic/mixed_lengths.fastq")
# positions 57, 58 and 60 have only 14, 8 and 2 bases, with medians 24, 23, 24.
# pb: per_base_quality WARN (median < 25). FastQC: those cells are NaN -> PASS
```

Every file with fewer than 101 reads at some position is affected (all nf-core FASTQ files
have exactly 100 reads, so FastQC prints `NaN` for every percentile there).

## 4. No quality-encoding detection (always Phred+33)

FastQC picks the offset from the lowest quality character in the file (`< 64` Sanger/33,
`'A'` Illumina 1.3/64, otherwise Illumina 1.5/64). `pb.fastqc` always subtracts 33, so every
quality from an Illumina 1.3/1.5 file is 31 too high. `basic_stats` also has no `Encoding`
entry.

```python
import polars_bio as pb

qc = pb.fastqc("tests/data/synthetic/phred64.fastq")   # offset 64, Phred 2..40
print(qc.per_base_quality.collect().row(0))  # (1, 52.17, 51.0, 43.0, 61.0, 37.0, 67.0)
print(qc.per_seq_quality.collect().head(3))  # qualities 48, 49, 50, ...
# FastQC: position 1 mean 21.17, median 20, q1 11, q3 30, p10 6, p90 36;
#         per-sequence qualities 17, 18, 19, ...
# statuses: per_base_quality pb PASS vs FastQC FAIL; per_seq_quality pb PASS vs FastQC WARN
```

The same quirk cuts the other way for FastQC: a Sanger file whose lowest quality is Q31 or
higher (character ≥ `'@'`) is detected by FastQC as Illumina 1.3/1.5. For that file `pb`
reports the intended values and FastQC doesn't.

## 5. Duplicate/overrepresented key: truncation at > 75bp instead of > 50bp

FastQC 0.12.1's `OverRepresentedSeqs.processSequence` keys each read by its **first 50bp when
the read is longer than 50bp** (or by `--dup_length`, when that option is set). This was
checked with `javap`:

```text
 51: aload_2
 52: invokevirtual String.length()
 55: bipush 50
 57: if_icmple 75          // length <= 50: keep the whole read
 66: bipush 50
 68: invokevirtual String.substring(0, 50)
```

`pb.fastqc` truncates only reads **longer than 75bp**, the rule from older FastQC versions.
Reads of 51–75bp that share their first 50bp are counted together by FastQC but kept apart by
`pb`:

```python
import random
from pathlib import Path
import polars_bio as pb

r = random.Random(5)
rs = lambda n: "".join(r.choice("ACGT") for _ in range(n))
head = rs(50)
seqs = [head + rs(10) for _ in range(20)] + [rs(60) for _ in range(980)]  # 60bp reads
Path("trunc60.fq").write_text(
    "".join(f"@r{i}\n{s}\n+\n" + "?" * 60 + "\n" for i, s in enumerate(seqs))
)

qc = pb.fastqc("trunc60.fq")
print(qc.overrepresented.collect().height)                      # 0
print(dict(qc.summary().collect().iter_rows())["overrepresented"])  # PASS
# FastQC: one row, the shared 50bp head, count 20, 2.0%  -> FAIL
```

On the fixtures this also changes which sequence text is shown: for `adapter_tail` (60bp
reads) FastQC lists 50bp sequences and `pb` lists the full 60bp reads. The same key feeds
Sequence Duplication Levels, so its percentages differ as well whenever 51–75bp reads share a
50bp prefix.

## 6. Sequence Length Distribution is not binned

FastQC bins lengths when the range is wide (interval 1, 2, 5, 10, … chosen so there are
fewer than 50 bins), includes empty bins, and labels the last bin up to `max + 1`. `pb.fastqc`
returns one row per length that occurs.

```python
import polars_bio as pb

print(pb.fastqc("tests/data/synthetic/mixed_lengths.fastq").seq_length.collect().head(4))
# pb:     length 0 -> 1, 20 -> 5, 22 -> 8, 23 -> 11, ...   (40 rows)
# FastQC: 0-1 -> 1, 2-3 -> 0, 4-5 -> 0, 6-7 -> 0, ...      (31 rows)
```

The counts are the same once re-binned; statuses agree.

## 7. Kmer Content is computed and reported

FastQC's default `limits.txt` has `kmer ignore 1`, so Kmer Content isn't run and doesn't
appear in `fastqc_data.txt` or `summary.txt`. `pb.fastqc` computes it by default and includes
it in `summary()`:

```python
import polars_bio as pb

print(dict(pb.fastqc("tests/data/synthetic/uniform_q30.fastq").summary().collect().iter_rows()))
# {..., 'kmer_content': 'PASS'}  -- FastQC reports no Kmer Content module
```

Pass `modules=[...]` without `"kmer_content"` to match FastQC's default module set.

## 8. Per tile quality: reported without tiles, and missing cells

When read names carry no Illumina tile, FastQC leaves Per tile sequence quality out of the
report. `pb.fastqc` returns an empty table with status `PASS`:

```python
import polars_bio as pb

qc = pb.fastqc("tests/data/synthetic/uniform_q30.fastq")   # names "u0", "u1", ...
print(qc.per_tile_quality.collect().shape)                          # (0, 3)
print(dict(qc.summary().collect().iter_rows())["per_tile_quality"])  # PASS
# FastQC: no "Per tile sequence quality" module at all
```

When tiles are present, `pb` finds them the same way FastQC does: from the whole header,
description included. For example, nf-core's `@ERR5069949.2151832 NS500628:121:HK3MMAFX2:2:21208:…`
gives tile 21208. Its per-position deviations match FastQC exactly wherever the tile has data.
Like FastQC, it averages over **all** tiles and counts a tile with no data at a position as 0.

The difference is in those empty cells. FastQC outputs every tile × bin, and an empty cell
gets the value `0 − average`: a large negative deviation that counts toward the status.
`pb` leaves those rows out:

```python
import polars_bio as pb

pt = pb.fastqc("tests/data/nfcore/test_1.fastq.gz").per_tile_quality.collect()
print(pt.height)   # 10342: one row per (tile, position) that has data
# 74 tiles x 151 positions = 11174 cells in FastQC's --nogroup output (832 of them empty)
```

(With grouping, FastQC first averages a tile's per-position means within each bin, over
positions where that tile has data, so most bins have data for every tile.)

## 9. Total Deduplicated Percentage is dropped by the accessor

FastQC reports `#Total Deduplicated Percentage` and bases its duplication status on it.
`pb.fastqc` computes it (metric `total_dedup_pct`, matching FastQC: 45.56 for `duplicates`),
but the `dup_levels` property keeps only the `pct` rows. This is the wrapper's code:

```python
    @property
    def dup_levels(self) -> pl.LazyFrame:
        self._require("dup_levels")
        return (
            self._module_rows("dup_levels")
            .filter(pl.col("metric") == "pct")
            .select(pl.col("label").alias("dup_level"), pl.col("value").alias("pct"))
        )
```

It's still reachable through the tidy frame:

```python
import polars as pl
import polars_bio as pb

qc = pb.fastqc("tests/data/synthetic/duplicates.fastq")
print(qc.tidy.filter((pl.col("module") == "dup_levels") & (pl.col("metric") == "total_dedup_pct"))
      .select("value").collect().item())   # 45.555555555555556 (FastQC: 45.55555555555556)
```

## 10. BAM input is not supported

FastQC reads BAM/SAM directly, reverse-complementing reverse-strand reads and keeping every
record. `pb.fastqc` is FASTQ-only, and a BAM path fails inside the FASTQ parser:

```python
import polars_bio as pb

pb.fastqc("tests/data/synthetic/reads_bam.bam")
# Exception: DataFusion error: External error: invalid name prefix
```

## 11. Output shape (format, not values)

These don't change any numbers, but they matter when comparing outputs or feeding MultiQC:

- **Statuses** are upper case (`PASS`/`WARN`/`FAIL`), keyed by `pb`'s module ids
  (`basic_stats`, `per_base_quality`, …), not FastQC's names.
- **`basic_stats`** has only `n_seq`, `total_bases`, `min_len`, `max_len` and `gc_pct`, all
  floats. It has no `Filename`, `File type`, `Encoding` or `Sequences flagged as poor quality`.
  `total_bases` isn't formatted (`7571.0` vs FastQC `7.5 kbp`), and `gc_pct` is unrounded
  (`50.07` vs FastQC's floored `%GC 50`).
- **`adapter_content`** is long format (`position, adapter, pct`), not one column per adapter.
- **`overrepresented`** is sorted by count only. FastQC lists equal counts in its own order.
- **`per_seq_quality`** and **`per_seq_gc`** use the column names `quality`/`gc_pct`.
- There is no `fastqc_data.txt`, `summary.txt` or HTML output.

## Where they agree

With grouping set aside (compare `pb` with FastQC `--nogroup`, or bin `pb`'s positions
yourself), `pb.fastqc` matched FastQC exactly on every Sanger-encoded test file for:

- read count, min/max length, total bases and %GC (after flooring);
- per-position **mean** quality;
- per-position base content and N content;
- per-sequence quality counts;
- **per-sequence GC content**: all 101 bins, including FastQC's GC-model smoothing;
- duplication level percentages and total deduplicated percentage (when no 51–75bp reads share
  a prefix; see item 5);
- adapter content values;
- per-tile deviations;
- listing the empty read as an overrepresented sequence when it passes the threshold (FastQC
  does this too);
- Adapter Content status `WARN` with no rows when every read is shorter than the adapters
  (FastQC does this too).
