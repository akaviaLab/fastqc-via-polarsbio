"""Per base sequence content."""

from __future__ import annotations

import pytest

from fastqc_pb.modules import per_base_content
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module, same


def test_exact_percentages() -> None:
    reads = [Read(f"r{i}", s, phred(30, 4)) for i, s in enumerate(["AGCT", "AGCT", "CGTA", "TGNA"])]
    res = run_module(per_base_content, reads)
    assert res.name == "Per base sequence content"
    assert res.table.columns == ["Base", "G", "A", "T", "C"]
    assert res.table.schema == per_base_content.SCHEMA
    assert get_rows(res) == [
        ("1", 0.0, 50.0, 25.0, 25.0),
        ("2", 100.0, 0.0, 0.0, 0.0),
        ("3", 0.0, 0.0, pytest.approx(100 / 3), pytest.approx(200 / 3)),  # N excluded
        ("4", 0.0, 50.0, 50.0, 0.0),
    ]
    assert res.status == "fail"


def single_base(counts: dict[str, int]) -> list[Read]:
    return [r for b, n in counts.items() for r in same(b, 30, n, prefix=b)]


@pytest.mark.parametrize(
    ("counts", "status"),
    [
        ({"A": 30, "T": 21, "G": 25, "C": 24}, "pass"),  # max diff 9
        ({"A": 31, "T": 20, "G": 25, "C": 24}, "warn"),  # |A-T| 11
        ({"A": 25, "T": 25, "G": 31, "C": 19}, "warn"),  # |G-C| 12
        ({"A": 40, "T": 19, "G": 21, "C": 20}, "fail"),  # |A-T| 21
    ],
)
def test_status(counts, status) -> None:
    assert run_module(per_base_content, single_base(counts)).status == status


def test_bin_without_acgt_is_zero() -> None:
    assert get_rows(run_module(per_base_content, same("N", 2, 3))) == [("1", 0.0, 0.0, 0.0, 0.0)]


def test_grouped_bin_sums_counts() -> None:
    seq = "C" * 9 + "AT" + "C" * 69
    got = get_rows(run_module(per_base_content, same(seq, 30, 3)))
    assert got[9] == ("10-11", 0.0, 50.0, 50.0, 0.0)
