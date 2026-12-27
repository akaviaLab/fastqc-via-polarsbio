"""Per sequence GC content. Exact expectations come from FastQC 0.12.1 runs."""

from __future__ import annotations

import random

import pytest

from fastqc_pb.modules import per_seq_gc
from helpers.fastq import Read, phred
from helpers.modules import get_rows, run_module


def gc_reads(length: int, gc: int, n: int, seed: int = 0) -> list[Read]:
    rng = random.Random(seed)  # noqa: S311
    reads = []
    for i in range(n):
        bases = [rng.choice("GC") for _ in range(gc)] + [
            rng.choice("AT") for _ in range(length - gc)
        ]
        rng.shuffle(bases)
        reads.append(Read(f"r{i}", "".join(bases), phred(30, length)))
    return reads


def expected_model(lo, hi) -> list[tuple[int, float]]:
    """Weights 0.5 at both ends, 1.0 in between."""
    return [(p, 0.5 if p in (lo, hi) else 1.0) for p in range(lo, hi + 1)]


@pytest.mark.parametrize(
    ("length", "g", "expected"),
    [
        (10, 3, expected_model(25, 35)),
        (7, 2, expected_model(21, 36)),
        (100, 50, [(50, 0.5), (51, 0.5)]),
        (10, 0, [(0, 1.0), (1, 1.0), (2, 1.0), (3, 1.0), (4, 1.0), (5, 0.5)]),
    ],
)
def test_gc_model_matches_fastqc(length, g, expected) -> None:
    model = per_seq_gc.gc_model(length)
    assert model[g] == [(p, pytest.approx(w)) for p, w in expected]


@pytest.mark.parametrize("length", [1, 2, 7, 10, 75, 101, 150])
def test_gc_model_shape(length) -> None:
    model = per_seq_gc.gc_model(length)
    assert len(model) == length + 1
    for entry in model:
        bins = [p for p, _ in entry]
        assert bins == sorted(bins) and all(0 <= p <= 100 for p in bins)
        assert all(0 < w <= 1 for _, w in entry)
        assert all(isinstance(w, float) for _, w in entry)  # not int 1
    # every percentage bin's claims add up to exactly 1 across all g
    totals: dict[int, float] = {}
    for entry in model:
        for p, w in entry:
            totals[p] = totals.get(p, 0.0) + w
    assert all(t == pytest.approx(1.0) for t in totals.values())


def test_compute_counts_match_fastqc_10bp_g3() -> None:
    res = run_module(per_seq_gc, gc_reads(10, 3, 200) + [Read("empty", "", "")])
    assert res.name == "Per sequence GC content"
    assert res.table.columns == ["GC Content", "Count"]
    assert res.table.schema == per_seq_gc.SCHEMA
    got = get_rows(res)
    assert [r[0] for r in got] == list(range(101))
    want = {25: 100.0, 35: 100.0} | {p: 200.0 for p in range(26, 35)}
    assert [r[1] for r in got] == [pytest.approx(want.get(p, 0.0)) for p in range(101)]
    assert res.status == "fail"  # FastQC: FAIL


def test_compute_100bp_spike_passes() -> None:
    res = run_module(per_seq_gc, gc_reads(100, 50, 200))
    got = dict(get_rows(res))
    assert got[50] == pytest.approx(100.0) and got[51] == pytest.approx(100.0)
    assert res.status == "pass"  # FastQC: PASS
