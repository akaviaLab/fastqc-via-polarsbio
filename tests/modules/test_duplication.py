"""Sequence Duplication Levels."""

from __future__ import annotations

import math

import pytest

from fastqc_pb.config import Config
from fastqc_pb.modules import duplication
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module
from helpers.synthetic import duplicates

LABELS = [
    "1",
    "2",
    "3",
    "4",
    "5",
    "6",
    "7",
    "8",
    "9",
    ">10",
    ">50",
    ">100",
    ">500",
    ">1k",
    ">5k",
    ">10k+",
]


def reads_from(seqs) -> list[Read]:
    return [Read(f"r{i}", s, phred(30, len(s))) for i, s in enumerate(seqs)]


@pytest.mark.parametrize(
    ("level", "slot"),
    [
        (1, 0),
        (9, 8),
        (10, 9),
        (50, 9),
        (51, 10),
        (100, 10),
        (101, 11),
        (500, 11),
        (501, 12),
        (1000, 12),
        (1001, 13),
        (5000, 13),
        (5001, 14),
        (10_000, 14),
        (10_001, 15),
        (10**6, 15),
    ],
)
def test_level_slot(level, slot) -> None:
    """Boundaries checked against FastQC 0.12.1 runs."""
    assert duplication.level_slot(level) == slot


@pytest.mark.parametrize(
    ("args", "want"),
    [
        ((10, 10, 2, 3), 3),  # limit never reached
        ((90, 100, 2, 20), 20),  # 100 - 20 < 90
        # p_not = prod_{i<10} (98-i)/(100-i) = (90*89)/(100*99); 3 / (1 - p_not)
        ((10, 100, 2, 3), 3 * 9900 / 1890),
    ],
)
def test_corrected_count(args, want) -> None:
    got = duplication.corrected_count(*args)
    assert got == pytest.approx(want)
    # ``==`` can't tell 3 from 3.0, and the early returns start from an int.
    assert isinstance(got, float)


def test_duplicates_fixture_exact() -> None:
    res = run_module(duplication, duplicates())  # 50x1, 20x2, 10x5, 2x20; 180 reads, 82 distinct
    assert res.name == "Sequence Duplication Levels"
    assert res.table.columns == ["Duplication Level", "Percentage of total"]
    assert res.table.schema == duplication.SCHEMA
    want = {"1": 50 / 180 * 100, "2": 40 / 180 * 100, "5": 50 / 180 * 100, ">10": 40 / 180 * 100}
    got = get_rows(res)
    assert [r[0] for r in got] == LABELS
    assert [r[1] for r in got] == [pytest.approx(want.get(lbl, 0.0)) for lbl in LABELS]
    assert res.extra["Total Deduplicated Percentage"] == pytest.approx(82 / 180 * 100)
    assert res.status == "fail"


def distinct(n: int, start: int = 0) -> list[str]:
    """n distinct 8bp ACGT sequences (base-4 digits of start..start+n-1)."""
    return ["".join("ACGT"[(i >> (2 * k)) & 3] for k in range(8)) for i in range(start, start + n)]


@pytest.mark.parametrize(
    ("seqs", "status", "dedup"),
    [
        (distinct(100), "pass", 100.0),
        # 30 singletons + 35 pairs: 65 distinct / 100 reads
        (distinct(30) + [s for s in distinct(35, start=30) for _ in range(2)], "warn", 65.0),
    ],
)
def test_status(seqs, status, dedup) -> None:
    res = run_module(duplication, reads_from(seqs))
    assert res.extra["Total Deduplicated Percentage"] == pytest.approx(dedup)
    assert res.status == status


def test_correction_applied_after_limit() -> None:
    # limit 2 reached at read 2: AAAA x5 and CCCC x3 tracked, GGGG/TTTT never
    seqs = ["AAAA", "CCCC", "AAAA", "GGGG", "AAAA", "CCCC", "TTTT", "AAAA", "CCCC", "AAAA"]
    res = run_module(duplication, reads_from(seqs), cfg=Config(dup_unique_limit=2))
    # corrected counts: d=5 -> 1/(1 - 5/10*4/9) = 9/7 ; d=3 -> 1/(1 - 7/10*6/9) = 15/8
    raw_total = 9 / 7 * 5 + 15 / 8 * 3
    got = dict(get_rows(res))
    assert got["5"] == pytest.approx(9 / 7 * 5 / raw_total * 100)
    assert got["3"] == pytest.approx(15 / 8 * 3 / raw_total * 100)
    assert res.extra["Total Deduplicated Percentage"] == pytest.approx(
        (9 / 7 + 15 / 8) / raw_total * 100
    )


def test_levels_sharing_a_slot_are_summed() -> None:
    a, b, c = distinct(3)
    res = run_module(duplication, reads_from([a] * 10 + [b] * 20 + [c] * 10))
    got = get_rows(res)
    assert [r[0] for r in got] == LABELS  # one ">10" row, not one per level
    assert [r[1] for r in got] == [100.0 if lbl == ">10" else 0.0 for lbl in LABELS]
    assert res.extra["Total Deduplicated Percentage"] == pytest.approx(3 / 40 * 100)


def test_no_reads() -> None:
    """FastQC 0.12.1 on an empty FASTQ: 100% deduplicated, pass, NaN in every row."""
    res = run_module(duplication, [])
    assert res.table.schema == duplication.SCHEMA
    got = get_rows(res)
    assert [r[0] for r in got] == LABELS
    assert all(math.isnan(r[1]) for r in got)
    assert res.extra["Total Deduplicated Percentage"] == 100.0
    assert res.status == "pass"
