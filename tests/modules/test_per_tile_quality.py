"""Per tile sequence quality (rules checked exactly against FastQC 0.12.1 goldens)."""

from __future__ import annotations

import pytest

from fastqc_pb.modules import per_tile_quality
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module, run_module_or_none, same


def tile_reads(tile_q: dict[int, int], n: int = 40, length: int = 2) -> list[Read]:
    reads = []
    for i in range(n):
        for tile, q in tile_q.items():
            reads.append(Read(f"SIM:1:FC:1:{tile}:{i}:0", "A" * length, phred(q, length)))
    return reads


def test_no_tiles_returns_none() -> None:
    assert run_module_or_none(per_tile_quality, same("ACGT", 30, 10)) is None


def test_disabled_tiles_return_none() -> None:
    reads = tile_reads({1101: 30}, n=3) + [Read("no_tile", "AA", phred(30, 2))]
    assert run_module_or_none(per_tile_quality, reads) is None


def test_deviation_values_and_warn_at_exactly_10() -> None:
    res = run_module(per_tile_quality, tile_reads({1101: 30, 1102: 30, 1103: 15}))
    assert res.name == "Per tile sequence quality"
    assert res.table.columns == ["Tile", "Base", "Mean"]
    assert res.table.schema == per_tile_quality.SCHEMA
    # average of tile means = 25 -> deviations +5, +5, -10
    assert get_rows(res) == [
        (1101, "1", pytest.approx(5.0)),
        (1101, "2", pytest.approx(5.0)),
        (1102, "1", pytest.approx(5.0)),
        (1102, "2", pytest.approx(5.0)),
        (1103, "1", pytest.approx(-10.0)),
        (1103, "2", pytest.approx(-10.0)),
    ]
    assert res.table.schema["Tile"].is_integer()
    assert res.status == "warn"  # max deviation 10 is not > 10


def test_fail_above_10() -> None:
    res = run_module(per_tile_quality, tile_reads({1101: 30, 1102: 30, 1103: 14}))
    assert res.status == "fail"  # 14 - 24.67 = -10.67


def test_pass_and_only_negative_deviation_counts() -> None:
    # tile 1101 is 16 above average, the others only 4 below: pass
    res = run_module(
        per_tile_quality, tile_reads({1101: 40, 1102: 20, 1103: 20, 1104: 20, 1105: 20})
    )
    assert res.status == "pass"


def test_tiles_sorted_numerically() -> None:
    res = run_module(per_tile_quality, tile_reads({10: 30, 2: 30}, length=1))
    assert [r[0] for r in get_rows(res)] == [2, 10]


def test_old_style_names() -> None:
    reads = [Read(f"HWI:1:{t}:{i}:0", "A", phred(30, 1)) for i in range(5) for t in (7, 8)]
    assert [r[0] for r in get_rows(run_module(per_tile_quality, reads))] == [7, 8]


def test_tiles_from_description() -> None:
    reads = [
        Read(f"SRR1.{i}", "A", phred(30 if i % 2 else 20, 1), desc=f"M:1:F:2:{2101 + i % 2}:5:6/1")
        for i in range(10)
    ]
    res = run_module(per_tile_quality, reads)
    assert get_rows(res) == [(2101, "1", pytest.approx(-5.0)), (2102, "1", pytest.approx(5.0))]


def test_bin_averages_position_means_where_tile_has_data() -> None:
    """Verified on FastQC: bin 78-79, tile 1 has Q30 at 78 (20 reads) and Q10 at 79 (10 reads)."""
    reads = []
    for i in range(10):
        reads.append(Read(f"S:1:F:1:1:{i}:1", "A" * 79, phred([30] * 78 + [10])))
        reads.append(Read(f"S:1:F:1:1:{i}:2", "A" * 78, phred(30, 78)))
        reads.append(Read(f"S:1:F:1:2:{i}:3", "A" * 79, phred(30, 79)))
    got = {(t, b): m for t, b, m in get_rows(run_module(per_tile_quality, reads))}
    # tile 1: mean of position means (30 + 10) / 2 = 20 (not pooled 23.3); tile 2: 30
    assert got[(1, "78-79")] == pytest.approx(-5.0)
    assert got[(2, "78-79")] == pytest.approx(5.0)


def test_tile_without_data_in_bin_counts_as_zero() -> None:
    # tile 1 reads are 1bp, tile 2 reads are 2bp: at position 2 tile 1 has no data -> 0.0
    reads = tile_reads({1: 30}, n=5, length=1) + tile_reads({2: 30}, n=5, length=2)
    got = {(t, b): m for t, b, m in get_rows(run_module(per_tile_quality, reads))}
    assert got[(1, "1")] == pytest.approx(0.0) and got[(2, "1")] == pytest.approx(0.0)
    assert got[(1, "2")] == pytest.approx(-15.0)  # 0 - (0 + 30) / 2
    assert got[(2, "2")] == pytest.approx(15.0)
    assert run_module(per_tile_quality, reads).status == "fail"


def test_grouped_bins() -> None:
    res = run_module(per_tile_quality, tile_reads({1: 30, 2: 30}, n=3, length=80))
    got = get_rows(res)
    assert len(got) == 2 * 45
    assert [r[1] for r in got[:11]] == [str(i) for i in range(1, 10)] + ["10-11", "12-13"]
