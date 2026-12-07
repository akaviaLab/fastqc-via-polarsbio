"""reader.py: format detection, scanning FASTQ/BAM, encoding detection."""

from __future__ import annotations

import polars as pl
import pytest

from fastqc_pb.reader import READ_COLUMNS, Encoding, detect_encoding, detect_format, scan_reads
from helpers.fastq import Read, phred, read_fastq, revcomp
from helpers.synthetic import bam_reads


@pytest.mark.parametrize(
    ("name", "fmt"),
    [
        ("x.fastq", "fastq"),
        ("x.fq", "fastq"),
        ("x.fastq.gz", "fastq"),
        ("x.fq.gz", "fastq"),
        ("x.fastq.bgz", "fastq"),
        ("x.fq.bgz", "fastq"),
        ("dir/sub/x.fastq.gz", "fastq"),
        ("x.bam", "bam"),
    ],
)
def test_detect_format(name, fmt) -> None:
    assert detect_format(name) == fmt


@pytest.mark.parametrize("name", ["x.txt", "x.sam", "x", "x.fasta"])
def test_detect_format_unknown(name) -> None:
    with pytest.raises(ValueError):
        detect_format(name)


@pytest.mark.parametrize(
    "fname", ["uniform_q30.fastq", "uniform_q30_gz.fastq.gz", "uniform_q30_bgzf.fastq.gz"]
)
def test_scan_fastq_variants(synthetic_dir, fname) -> None:
    lf = scan_reads(synthetic_dir / fname)
    assert isinstance(lf, pl.LazyFrame)
    df = lf.collect()
    assert tuple(df.columns) == READ_COLUMNS
    assert all(df.schema[c] == pl.String for c in READ_COLUMNS)
    expected = read_fastq(synthetic_dir / "uniform_q30.fastq")
    assert df["sequence"].to_list() == [r.seq for r in expected]
    assert df["quality_scores"].to_list() == [r.qual for r in expected]


def test_scan_fastq_description(synthetic_dir) -> None:
    df = scan_reads(synthetic_dir / "sra_tiles.fastq").collect()
    assert df["name"][0] == "SRR000001.1"
    assert df["description"][0] == "SIM:1:FCX:2:2101:100:200/1"
    plain = scan_reads(synthetic_dir / "uniform_q30.fastq").collect()
    assert plain["description"].null_count() == plain.height


def test_scan_fastq_bgz_extension(write_reads) -> None:
    reads = [Read("a", "ACGT", "IIII"), Read("b", "GG", "##")]
    path = write_reads(reads, "x.fastq.bgz", compress="bgzf")
    df = scan_reads(path).collect()
    assert df["sequence"].to_list() == ["ACGT", "GG"]


def test_scan_accepts_str_path(synthetic_dir) -> None:
    df = scan_reads(str(synthetic_dir / "uniform_q30.fastq")).collect()
    assert df.height == 150


def test_scan_explicit_format_overrides_extension(write_reads) -> None:
    path = write_reads([Read("a", "ACGT", "IIII")], "reads.txt")
    with pytest.raises(ValueError):
        scan_reads(path)
    assert scan_reads(path, fmt="fastq").collect()["sequence"].to_list() == ["ACGT"]


@pytest.mark.parametrize(
    ("fname", "fmt"),
    [
        ("uniform_q30.fastq", "fastq"),
        ("uniform_q30_gz.fastq.gz", "fastq"),
        ("uniform_q30_bgzf.fastq.gz", "fastq"),
        ("reads_bam.bam", "bam"),
    ],
)
def test_scan_explicit_format_matches_auto(synthetic_dir, fname, fmt) -> None:
    path = synthetic_dir / fname
    explicit = scan_reads(path, fmt=fmt).collect()
    assert tuple(explicit.columns) == READ_COLUMNS
    assert explicit.equals(scan_reads(path).collect())


def test_scan_explicit_bam_overrides_extension(write_reads) -> None:
    stored = [Read("fwd", "AACG", "IIII", 0), Read("rev", revcomp("AACG"), "#+5?", 16)]
    path = write_reads(stored, "x.bam")
    path = path.rename(path.with_name("reads.dat"))
    with pytest.raises(ValueError):
        scan_reads(path)
    df = scan_reads(path, fmt="bam").collect()
    assert df["sequence"].to_list() == ["AACG", "AACG"]
    assert df["quality_scores"].to_list() == ["IIII", "?5+#"]


def test_scan_explicit_fastq_overrides_bam_extension(write_reads) -> None:
    path = write_reads([Read("a", "ACGT", "IIII")], "reads.fastq")
    path = path.rename(path.with_name("reads.bam"))
    df = scan_reads(path, fmt="fastq").collect()
    assert df["sequence"].to_list() == ["ACGT"]


@pytest.mark.parametrize(
    ("fname", "fmt"),
    [
        ("reads_bam.bam", "fastq"),
        ("uniform_q30.fastq", "bam"),
        ("uniform_q30_gz.fastq.gz", "bam"),
        ("uniform_q30_bgzf.fastq.gz", "bam"),
    ],
)
def test_scan_wrong_explicit_format_fails(synthetic_dir, fname, fmt) -> None:
    # polars-bio scans lazily, so the error surfaces on collect at the latest
    with pytest.raises(pl.exceptions.ComputeError):
        scan_reads(synthetic_dir / fname, fmt=fmt).collect()


@pytest.mark.parametrize(
    ("reads", "real_name", "fake_name"),
    [
        ([Read("a", "ACGT", "IIII")], "r.fastq", "r.bam"),
        ([Read("a", "ACGT", "IIII", 0)], "r.bam", "r.fastq"),
    ],
)
def test_scan_misnamed_file_fails_with_auto(write_reads, reads, real_name, fake_name) -> None:
    path = write_reads(reads, real_name)
    path = path.rename(path.with_name(fake_name))
    with pytest.raises(pl.exceptions.ComputeError):
        scan_reads(path).collect()


def test_scan_missing_file(tmp_path) -> None:
    with pytest.raises(FileNotFoundError):
        scan_reads(tmp_path / "nope.fastq")


def test_scan_empty_read_kept(synthetic_dir) -> None:
    df = scan_reads(synthetic_dir / "mixed_lengths.fastq").collect()
    assert df.height == 200
    assert df["sequence"][0] == "" and df["quality_scores"][0] == ""


def test_scan_bam_reorients_reverse_reads_and_keeps_all_records(synthetic_dir) -> None:
    df = scan_reads(synthetic_dir / "reads_bam.bam").collect()
    assert tuple(df.columns) == READ_COLUMNS
    original = bam_reads()
    assert df.height == len(original)  # unmapped, secondary and supplementary kept
    assert df["sequence"].to_list() == [r.seq for r in original]
    assert df["quality_scores"].to_list() == [r.qual for r in original]
    assert df["description"].null_count() == df.height


def test_scan_bam_small(write_reads) -> None:
    # stored as an aligner would: reverse read is revcomp'd with reversed quality
    stored = [
        Read("fwd", "AACG", phred([30, 20, 10, 2]), 0),
        Read("rev", revcomp("AACG"), phred([30, 20, 10, 2])[::-1], 16),
        Read("un", "TTTT", phred(30, 4), 4),
        Read("sec", "GGGG", phred(30, 4), 256),
        Read("sup", "CCCC", phred(30, 4), 2048),
        Read("rev_sec", revcomp("ACCA"), phred([1, 2, 3, 4])[::-1], 16 | 256),
    ]
    df = scan_reads(write_reads(stored, "x.bam")).collect()
    assert df["name"].to_list() == ["fwd", "rev", "un", "sec", "sup", "rev_sec"]
    assert df["sequence"].to_list() == ["AACG", "AACG", "TTTT", "GGGG", "CCCC", "ACCA"]
    assert df["quality_scores"][1] == phred([30, 20, 10, 2])
    assert df["quality_scores"][5] == phred([1, 2, 3, 4])


@pytest.mark.parametrize(
    ("min_char", "expected"),
    [
        (33, Encoding("Sanger / Illumina 1.9", 33)),
        (35, Encoding("Sanger / Illumina 1.9", 33)),
        (63, Encoding("Sanger / Illumina 1.9", 33)),
        (64, Encoding("Illumina 1.5", 64)),
        (65, Encoding("Illumina 1.3", 64)),
        (66, Encoding("Illumina 1.5", 64)),
        (73, Encoding("Illumina 1.5", 64)),
        (126, Encoding("Illumina 1.5", 64)),
    ],
)
def test_detect_encoding(min_char, expected) -> None:
    assert detect_encoding(min_char) == expected


@pytest.mark.parametrize("min_char", [0, 32, 127, 200])
def test_detect_encoding_out_of_range(min_char) -> None:
    with pytest.raises(ValueError):
        detect_encoding(min_char)
