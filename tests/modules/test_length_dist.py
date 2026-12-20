"""Sequence Length Distribution. Bin labels checked against FastQC 0.12.1."""

from __future__ import annotations

import polars as pl
import pytest

from fastqc_pb.modules import length_dist
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module


def reads_of_lengths(lengths) -> list[Read]:
    return [Read(f"r{i}", "A" * n, phred(30, n)) for i, n in enumerate(lengths)]


def test_single_length() -> None:
    res = run_module(length_dist, reads_of_lengths([50, 50, 50]))
    assert res.name == "Sequence Length Distribution"
    assert res.table.columns == ["Length", "Count"]
    assert res.table.schema == length_dist.SCHEMA
    assert get_rows(res) == [("50", 3.0)]
    assert res.table.schema == pl.Schema({"Length": pl.String, "Count": pl.Float64})
    assert res.status == "pass"


def test_zero_length_fails_and_bins_are_singletons() -> None:
    res = run_module(length_dist, reads_of_lengths([0, 5, 10]))
    want = {0: 1.0, 5: 1.0, 10: 1.0}
    assert get_rows(res) == [(str(n), want.get(n, 0.0)) for n in range(11)]
    assert res.status == "fail"


def test_varying_lengths_warn() -> None:
    res = run_module(length_dist, reads_of_lengths([5, 10]))
    assert [r[0] for r in get_rows(res)] == [str(n) for n in range(5, 11)]
    assert res.status == "warn"


def test_interval_5_with_overshooting_last_label() -> None:
    got = get_rows(run_module(length_dist, reads_of_lengths(range(50, 151))))
    assert [r[0] for r in got] == [f"{s}-{s + 4}" for s in range(50, 150, 5)] + ["150-151"]
    assert [r[1] for r in got] == [5.0] * 20 + [1.0]


def test_interval_10_from_zero() -> None:
    got = get_rows(run_module(length_dist, reads_of_lengths(range(1, 301))))
    assert [r[0] for r in got] == [f"{s}-{s + 9}" for s in range(0, 300, 10)] + ["300-301"]
    assert [r[1] for r in got] == [9.0] + [10.0] * 29 + [1.0]


def test_full_last_bin_not_overshot() -> None:
    got = get_rows(run_module(length_dist, reads_of_lengths([5, 309])))
    assert len(got) == 31
    assert got[0] == ("0-9", 1.0) and got[-1] == ("300-309", 1.0)
    assert all(c == 0.0 for _, c in got[1:-1])


def test_ignore_thresholds(limits) -> None:
    limits["sequence_length"]["warn"] = 0
    limits["sequence_length"]["error"] = 0
    assert run_module(length_dist, reads_of_lengths([0, 5]), limits=limits).status == "pass"


@pytest.mark.parametrize(("lengths", "rows_"), [([20, 60], 41), ([0, 10], 11)])
def test_interval_1_ranges(lengths, rows_) -> None:
    assert len(get_rows(run_module(length_dist, reads_of_lengths(lengths)))) == rows_
