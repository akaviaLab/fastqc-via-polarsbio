"""Probe the polars-bio API that the reader relies on (passes without our code)."""

from __future__ import annotations

import polars as pl
import polars_bio as pb
import pytest

from helpers.fastq import read_fastq
from helpers.synthetic import bam_records

READ_COLS = ("name", "sequence", "quality_scores")


@pytest.mark.parametrize(
    "fname", ["uniform_q30.fastq", "uniform_q30_gz.fastq.gz", "uniform_q30_bgzf.fastq.gz"]
)
def test_scan_fastq_schema_and_content(synthetic_dir, fname) -> None:
    lf = pb.scan_fastq(str(synthetic_dir / fname))
    schema = lf.collect_schema()
    for col in READ_COLS:
        assert schema[col] == pl.String
    df = lf.select(READ_COLS).collect()
    expected = read_fastq(synthetic_dir / "uniform_q30.fastq")
    assert df["sequence"].to_list() == [r.seq for r in expected]
    assert df["quality_scores"].to_list() == [r.qual for r in expected]
    assert df["name"].to_list() == [r.name for r in expected]


def test_scan_fastq_description(synthetic_dir) -> None:
    df = pb.scan_fastq(str(synthetic_dir / "sra_tiles.fastq")).collect()
    assert df.schema["description"] == pl.String
    assert df["name"][0] == "SRR000001.1"
    assert df["description"][0] == "SIM:1:FCX:2:2101:100:200/1"
    plain = pb.scan_fastq(str(synthetic_dir / "uniform_q30.fastq")).collect()
    assert plain["description"].null_count() == plain.height


def test_scan_fastq_keeps_empty_reads(synthetic_dir) -> None:
    df = pb.scan_fastq(str(synthetic_dir / "mixed_lengths.fastq")).collect()
    assert df.height == 200
    assert df["sequence"][0] == ""
    assert df["quality_scores"][0] == ""


def test_scan_bam_schema_and_stored_orientation(synthetic_dir) -> None:
    lf = pb.scan_bam(str(synthetic_dir / "reads_bam.bam"))
    schema = lf.collect_schema()
    for col in READ_COLS:
        assert schema[col] == pl.String
    assert schema["flags"] in (pl.UInt32, pl.UInt16, pl.Int32, pl.Int64, pl.UInt64)
    df = lf.select(*READ_COLS, "flags").collect()
    stored = bam_records()
    assert df.height == len(stored)  # every record, incl. unmapped/secondary/supplementary
    assert df["sequence"].to_list() == [r.seq for r in stored]  # as stored, not re-oriented
    assert df["quality_scores"].to_list() == [r.qual for r in stored]
    assert df["flags"].to_list() == [r.flag for r in stored]
