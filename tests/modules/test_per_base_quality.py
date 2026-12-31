"""Per base sequence quality."""

from __future__ import annotations

import math

import pytest

from fastqc_pb.config import Config
from fastqc_pb.modules import per_base_quality
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module, run_module_or_none, same

NaN = float("nan")


def approx_rows(got, want) -> None:
    assert len(got) == len(want)
    for g, w in zip(got, want, strict=True):
        assert g[0] == w[0]
        for a, b in zip(g[1:], w[1:], strict=True):
            assert (math.isnan(a) and math.isnan(b)) or a == pytest.approx(b), (g, w)


def test_exact_values_101_reads() -> None:
    reads = [Read(f"r{i}", "ACG", phred([30, 20 if i < 51 else 40, 2])) for i in range(101)]
    res = run_module(per_base_quality, reads)
    assert res.name == "Per base sequence quality"
    assert res.table.columns == [
        "Base",
        "Mean",
        "Median",
        "Lower Quartile",
        "Upper Quartile",
        "10th Percentile",
        "90th Percentile",
    ]
    assert res.table.schema == per_base_quality.SCHEMA
    approx_rows(
        get_rows(res),
        [
            ("1", 30.0, 30.0, 30.0, 30.0, 30.0, 30.0),
            # 51 x Q20 + 50 x Q40; thresholds 101*p//100 -> 50, 25, 75, 10, 90
            ("2", 3020 / 101, 20.0, 20.0, 40.0, 20.0, 40.0),
            ("3", 2.0, 2.0, 2.0, 2.0, 2.0, 2.0),
        ],
    )
    assert res.status == "fail"  # median 2 < 20


def test_percentiles_nan_at_or_below_100_bases() -> None:
    res = run_module(per_base_quality, same("ACG", 2, 100))
    approx_rows(get_rows(res), [(str(p), 2.0, NaN, NaN, NaN, NaN, NaN) for p in (1, 2, 3)])
    assert res.status == "pass"  # NaN quartiles/medians are skipped


def test_positions_with_few_bases_are_nan() -> None:
    reads = same("ACG", 30, 101) + same("ACGTA", 20, 50, prefix="s")
    got = get_rows(run_module(per_base_quality, reads))
    assert got[2][2] == pytest.approx(30.0)  # position 3: 151 bases (50 x Q20, 101 x Q30)
    assert got[3][1] == pytest.approx(20.0) and math.isnan(got[3][2])  # position 4: 50 bases
    assert math.isnan(got[4][2])


def test_bin_averages_positions_and_percentiles_only_over_large_positions() -> None:
    # max_len 79 -> interval 2 -> last bin "78-79"; position 79 has only 10 bases
    q78 = [30] * 78
    reads = [Read(f"a{i}", "A" * 78, phred(q78)) for i in range(101)]
    reads += [Read(f"b{i}", "A" * 79, phred(q78 + [10])) for i in range(10)]
    last = get_rows(run_module(per_base_quality, reads))[-1]
    assert last[0] == "78-79"
    assert last[1] == pytest.approx(20.0)  # mean of position means 30 and 10
    assert last[2] == pytest.approx(30.0)  # median from position 78 only


def test_grouping_averages() -> None:
    q = [30] * 80
    q[9] = 20  # position 10; position 11 stays 30
    res = run_module(per_base_quality, [Read(f"r{i}", "A" * 80, phred(q)) for i in range(101)])
    got = get_rows(res)
    assert len(got) == 45
    assert [r[0] for r in got][8:11] == ["9", "10-11", "12-13"]
    assert got[9][1:] == pytest.approx((25.0,) * 6)
    assert got[-1][0] == "80"


def test_nogroup() -> None:
    reads = same("A" * 80, 30, 101)
    assert len(get_rows(run_module(per_base_quality, reads, cfg=Config(nogroup=True)))) == 80


def test_phred64_offset() -> None:
    res = run_module(per_base_quality, [Read(f"r{i}", "ACG", "hhh") for i in range(101)])
    assert get_rows(res)[0][1:] == pytest.approx((40.0,) * 6)


@pytest.mark.parametrize(
    ("spec", "status"),
    [
        ([(25, 101)], "pass"),  # median 25 is not < 25
        ([(24, 101)], "warn"),
        ([(20, 101)], "warn"),  # median 20 is not < 20
        ([(19, 101)], "fail"),
        ([(9, 30), (30, 71)], "warn"),  # lower quartile 9 < 10, median 30
        ([(5, 30), (30, 71)], "warn"),  # lower quartile 5 is not < 5
        ([(4, 30), (30, 71)], "fail"),
    ],
)
def test_status_boundaries(spec, status) -> None:
    reads = [r for q, n in spec for r in same("A", q, n, prefix=f"q{q}_")]
    assert run_module(per_base_quality, reads).status == status


def test_custom_limits(limits) -> None:
    limits["quality_base_median"]["warn"] = 31
    assert run_module(per_base_quality, same("A", 30, 101), limits=limits).status == "warn"


@pytest.mark.parametrize(
    "reads",
    [
        [],
        [Read("a", "", ""), Read("b", "", "")],
    ],
    ids=["no_reads", "zero_length_reads"],
)
def test_no_bases_returns_none(reads) -> None:
    # FastQC 0.12.1 leaves this module out of fastqc_data.txt and summary.txt for both
    # inputs (checked with fastqc).
    assert run_module_or_none(per_base_quality, reads) is None
