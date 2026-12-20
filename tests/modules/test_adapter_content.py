"""Adapter Content."""

from __future__ import annotations

import polars as pl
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
    assert res.table.columns == ["Position", *NAMES]
    assert res.table.schema == adapter_content.schema(NAMES)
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
    assert res.table.columns == ["Position", *NAMES]
    assert res.table.schema == adapter_content.schema(NAMES)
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
    assert res.table.columns == ["Position", "MyAd"]
    assert res.table.schema == adapter_content.schema(["MyAd"])
    got = get_rows(res)
    assert len(got) == 12 - 8 + 1
    assert got[2] == ("3", pytest.approx(10.0))


# Toy adapters where C overlaps the end of A. Expected values below are FastQC 0.12.1's
# output (``fastqc --nogroup -a``) on the same reads.
TOY_ADAPTERS = "A\tAAAACCCC\nB\tGGGGTTTT\nC\tCCCCGGGG\n"


def run_toy(tmp_path, reads: list[Read]) -> list[tuple]:
    p = tmp_path / "toy_adapters.txt"
    p.write_text(TOY_ADAPTERS)
    res = run_module(adapter_content, reads, cfg=Config(adapters_path=p, nogroup=True))
    assert res.table.columns == ["Position", "A", "B", "C"]
    assert res.table.schema == adapter_content.schema(["A", "B", "C"])
    return get_rows(res)


def test_each_adapter_counted_independently(tmp_path) -> None:
    """Read 1 has A at 1 and B at 13; read 2 has A at 1, C at 5 (overlapping A) and B at 9."""
    reads = [
        Read("r1", "AAAACCCC" + "TTTT" + "GGGGTTTT" + "TTTT", phred(30, 24)),
        Read("r2", "AAAACCCCGGGGTTTT" + "T" * 8, phred(30, 24)),
        Read("r3", "T" * 24, phred(30, 24)),
        Read("r4", "T" * 24, phred(30, 24)),
    ]
    got = run_toy(tmp_path, reads)
    b = [0.0] * 8 + [25.0] * 4 + [50.0] * 5
    c = [0.0] * 4 + [25.0] * 13
    assert got == [(str(p), 50.0, b[p - 1], c[p - 1]) for p in range(1, 18)]


@pytest.mark.parametrize("short_first", [True, False])
def test_read_order_does_not_matter(tmp_path, short_first) -> None:
    """A 10bp read with A at 1 counts at all 13 positions, even past its own end."""
    short = [Read("s", "AAAACCCCTT", phred(30, 10))]
    long = [Read(f"l{i}", "T" * 20, phred(30, 20)) for i in range(3)]
    got = run_toy(tmp_path, short + long if short_first else long + short)
    assert got == [(str(p), 25.0, 0.0, 0.0) for p in range(1, 14)]


def test_lowercase_reads_match(tmp_path) -> None:
    reads = [Read("lo", "aaaacccc" + "T" * 12, phred(30, 20)), Read("t", "T" * 20, phred(30, 20))]
    got = run_toy(tmp_path, reads)
    assert got == [(str(p), 50.0, 0.0, 0.0) for p in range(1, 14)]


def test_schema_position_then_float_per_adapter() -> None:
    assert adapter_content.schema(["B", "A"]) == pl.Schema(
        {"Position": pl.String, "B": pl.Float64, "A": pl.Float64}
    )
    assert adapter_content.schema([]) == pl.Schema({"Position": pl.String})


@pytest.mark.parametrize("names", [["A", "A"], ["Position"]])
def test_schema_rejects_clashing_names(names) -> None:
    with pytest.raises(pl.exceptions.DuplicateError):
        adapter_content.schema(names)
