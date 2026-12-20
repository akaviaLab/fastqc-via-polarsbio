"""Per sequence quality scores."""

from __future__ import annotations

import polars as pl
import pytest

from fastqc_pb.modules import per_seq_quality
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module, same


def test_histogram_exact() -> None:
    reads = [
        Read("a", "ACGT", phred([30, 30, 30, 30])),  # mean 30
        Read("b", "ACGT", phred([30, 30, 30, 31])),  # mean 30.25 -> 30
        Read("c", "ACGT", phred([20, 21, 20, 21])),  # mean 20.5 -> 20
        Read("e", "", ""),  # excluded
    ]
    res = run_module(per_seq_quality, reads)
    assert res.name == "Per sequence quality scores"
    assert res.table.columns == ["Quality", "Count"]
    assert res.table.schema == per_seq_quality.SCHEMA
    assert get_rows(res) == [(20, 1.0)] + [(q, 0.0) for q in range(21, 30)] + [(30, 2.0)]
    assert res.table.schema["Quality"].is_integer()
    assert res.table.schema["Count"] == pl.Float64
    assert res.status == "pass"


@pytest.mark.parametrize(
    ("q", "status"), [(28, "pass"), (27, "warn"), (21, "warn"), (20, "fail"), (5, "fail")]
)
def test_status_uses_less_or_equal(q, status) -> None:
    assert run_module(per_seq_quality, same("ACGT", q, 5)).status == status


def test_mode_tie_takes_lowest() -> None:
    reads = same("ACGT", 25, 2) + same("ACGT", 35, 2, prefix="s")
    assert run_module(per_seq_quality, reads).status == "warn"  # mode 25, not 35
