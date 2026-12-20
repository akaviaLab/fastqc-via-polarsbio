"""Per base N content."""

from __future__ import annotations

import pytest

from fastqc_pb.modules import n_content
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module, same


def test_exact_values() -> None:
    reads = [Read(f"r{i}", s, phred(30, 3)) for i, s in enumerate(["NAC", "AAC", "ACN", "GCN"])]
    res = run_module(n_content, reads)
    assert res.name == "Per base N content"
    assert res.table.columns == ["Base", "N-Count"]
    assert res.table.schema == n_content.SCHEMA
    assert get_rows(res) == [("1", 25.0), ("2", 0.0), ("3", 50.0)]
    assert res.status == "fail"


@pytest.mark.parametrize(
    ("n", "status"), [(0, "pass"), (4, "pass"), (6, "warn"), (19, "warn"), (21, "fail")]
)
def test_status(n, status) -> None:
    reads = same("N", 2, n, prefix="n") + same("A", 30, 100 - n, prefix="a")
    assert run_module(n_content, reads).status == status


def test_grouped_bin() -> None:
    seq = "A" * 9 + "NA" + "A" * 69
    assert get_rows(run_module(n_content, same(seq, 30, 4)))[9] == ("10-11", 50.0)
