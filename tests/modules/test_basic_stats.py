"""Basic Statistics."""

from __future__ import annotations

import polars as pl
import pytest

from fastqc_pb.modules import basic_stats
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module, same


def test_rows_exact() -> None:
    reads = [
        Read("a", "GGCCAT", phred(30, 6)),
        Read("b", "ATAT", phred(30, 4)),
        Read("c", "ACGN", phred(30, 4)),
    ]
    res = run_module(basic_stats, reads, filename="sample.fastq")
    assert res.name == "Basic Statistics"
    assert res.status == "pass"
    assert res.table.columns == ["Measure", "Value"]
    assert res.table.schema == basic_stats.SCHEMA
    assert get_rows(res) == [
        ("Filename", "sample.fastq"),
        ("File type", "Conventional base calls"),
        ("Encoding", "Sanger / Illumina 1.9"),
        ("Total Sequences", "3"),
        ("Total Bases", "14 bp"),
        ("Sequences flagged as poor quality", "0"),
        ("Sequence length", "4-6"),
        ("%GC", "46"),  # 6 G/C of 13 ACGT bases (N excluded): 600 // 13
    ]
    assert res.table.schema == pl.Schema({"Measure": pl.String, "Value": pl.String})


def get_value(res, measure) -> str:
    return dict(get_rows(res))[measure]


def test_equal_lengths_single_number() -> None:
    assert get_value(run_module(basic_stats, same("ACGTA", 30, 3)), "Sequence length") == "5"


def test_length_zero_counts_in_range() -> None:
    reads = [Read("e", "", ""), Read("a", "ACG", phred(30, 3))]
    assert get_value(run_module(basic_stats, reads), "Sequence length") == "0-3"


def test_encoding_illumina_15() -> None:
    reads = [Read("a", "ACG", "hhB"), Read("b", "ACG", "hhh")]
    assert get_value(run_module(basic_stats, reads), "Encoding") == "Illumina 1.5"


def test_gc_integer_floor() -> None:
    reads = same("GGA", 30, 1)  # 2/3 -> 66
    assert get_value(run_module(basic_stats, reads), "%GC") == "66"


@pytest.mark.parametrize(
    ("n", "text"),
    [
        (0, "0 bp"),
        (903, "903 bp"),
        (999, "999 bp"),
        (1_000, "1 kbp"),
        (1_500, "1.5 kbp"),
        (1_999, "1.9 kbp"),
        (3_000, "3 kbp"),
        (1_000_000, "1 Mbp"),
        (1_050_000, "1 Mbp"),
        (1_414_000, "1.4 Mbp"),
        (2_500_000_000, "2.5 Gbp"),
    ],
)
def test_format_total_bases(n, text) -> None:
    assert basic_stats.format_total_bases(n) == text
