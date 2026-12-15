"""Adapter Content."""

from __future__ import annotations

import pytest

from fastqc_pb.config import Config
from fastqc_pb.modules import adapter_content
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module

AD = "AGATCGGAAGAG"
NAMES = [
    "Illumina Universal Adapter",
    "Illumina Small RNA 3' Adapter",
    "Illumina Small RNA 5' Adapter",
    "Nextera Transposase Sequence",
    "PolyA",
    "PolyG",
]


def with_adapter(pos: int | None, n: int, length: int = 20, prefix: str = "r") -> list[Read]:
    """n reads of T's, with the universal adapter at 1-based ``pos`` (or none)."""
    reads = []
    for i in range(n):
        seq = ["T"] * length
        if pos is not None:
            seq[pos - 1 : pos - 1 + len(AD)] = AD
        reads.append(Read(f"{prefix}{i}", "".join(seq), phred(30, length)))
    return reads


def test_cumulative_percentages() -> None:
    reads = (
        with_adapter(3, 10, prefix="a") + with_adapter(6, 5, prefix="b") + with_adapter(None, 85)
    )
    res = run_module(adapter_content, reads)
    assert res.name == "Adapter Content"
    assert res.columns == ["Position", *NAMES]
    got = get_rows(res)
    assert [r[0] for r in got] == [str(p) for p in range(1, 10)]  # 20 - 12 + 1 positions
    assert [r[1] for r in got] == [0.0, 0.0, 10.0, 10.0, 10.0, 15.0, 15.0, 15.0, 15.0]
    assert all(v == 0.0 for r in got for v in r[2:])
    assert res.status == "fail"


@pytest.mark.parametrize(
    ("k", "status"), [(4, "pass"), (5, "pass"), (6, "warn"), (10, "warn"), (11, "fail")]
)
def test_status(k, status) -> None:
    reads = with_adapter(1, k, prefix="a") + with_adapter(None, 100 - k)
    assert run_module(adapter_content, reads).status == status


def test_reads_shorter_than_adapters_warn_with_no_rows() -> None:
    res = run_module(adapter_content, with_adapter(None, 120, length=10))
    assert res.table.height == 0
    assert res.columns == ["Position", *NAMES]
    assert res.status == "warn"  # FastQC 0.12.1 does this


def test_grouped_positions() -> None:
    reads = with_adapter(11, 10, length=100, prefix="a") + with_adapter(None, 90, length=100)
    got = get_rows(run_module(adapter_content, reads))
    assert len(got) == 49  # span 89 -> interval 2 -> 9 + 40 bins
    assert got[9][0] == "10-11" and got[9][1] == pytest.approx(5.0)  # mean of 0% and 10%
    assert got[-1][0] == "88-89" and got[-1][1] == pytest.approx(10.0)


def test_polya_column() -> None:
    reads = [Read("p", "C" * 4 + "A" * 16, phred(30, 20))] + with_adapter(None, 99)
    got = get_rows(run_module(adapter_content, reads))
    assert got[4][5] == pytest.approx(1.0)  # PolyA from position 5
    assert got[3][5] == 0.0


def test_custom_adapters(tmp_path) -> None:
    p = tmp_path / "ad.txt"
    p.write_text("MyAd\tCCCCGGGG\n")
    reads = [Read("x", "TT" + "CCCCGGGG" + "TT", phred(30, 12))] + with_adapter(None, 9, length=12)
    res = run_module(adapter_content, reads, cfg=Config(adapters_path=p))
    assert res.columns == ["Position", "MyAd"]
    got = get_rows(res)
    assert len(got) == 12 - 8 + 1
    assert got[2] == ("3", pytest.approx(10.0))
