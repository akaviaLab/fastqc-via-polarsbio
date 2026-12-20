"""Second oracle: polars-bio's own ``pb.fastqc`` (FASTQ only).

Only values where pb.fastqc agrees with FastQC 0.12.1 are compared (checked when these
tests were written): read count, min/max length, per-position mean quality, base
content and N content (ungrouped), and non-zero per-sequence quality counts. Statuses
are not compared: pb.fastqc's differ from FastQC's. All known disagreements are
documented in docs/pb_fastqc_vs_fastqc.md.
"""

from __future__ import annotations

import polars_bio as pb
import pytest
from polars_bio.fastqc_op import FastQCResult

from fastqc_pb.config import Config
from fastqc_pb.pipeline import run
from fastqc_pb.types import ModuleResult

FIXTURES = [
    "uniform_q30.fastq",
    "uniform_q30_gz.fastq.gz",
    "mixed_lengths.fastq",
    "n_heavy.fastq",
    "illumina_tiles.fastq",
    "adapter_tail.fastq",
    "duplicates.fastq",
    "gc_skewed.fastq",
    "long_reads_200bp.fastq",
]


@pytest.fixture(scope="module", params=FIXTURES)
def both(request, synthetic_dir) -> tuple[dict[str, ModuleResult], FastQCResult]:
    path = synthetic_dir / request.param
    ours = {r.name: r for r in run(path, Config(nogroup=True))}
    return ours, pb.fastqc(str(path))


def by_label(result, col) -> dict[str, object]:
    return {row[0]: row[result.table.columns.index(col)] for row in result.table.rows()}


def test_basic_counts(both) -> None:
    ours, qc = both
    stats = dict(qc.basic_stats.collect().iter_rows())
    basic = dict(ours["Basic Statistics"].table.rows())
    assert int(basic["Total Sequences"]) == int(stats["n_seq"])
    lo, _, hi = basic["Sequence length"].partition("-")
    assert (int(lo), int(hi or lo)) == (int(stats["min_len"]), int(stats["max_len"]))


@pytest.mark.parametrize(
    ("pb_module", "our_module", "pairs"),
    [
        ("per_base_quality", "Per base sequence quality", [("mean", "Mean")]),
        (
            "per_base_content",
            "Per base sequence content",
            [("G", "G"), ("A", "A"), ("T", "T"), ("C", "C")],
        ),
        ("per_base_n", "Per base N content", [("n_pct", "N-Count")]),
    ],
)
def test_per_position(both, pb_module, our_module, pairs) -> None:
    ours, qc = both
    theirs = getattr(qc, pb_module).collect()
    res = ours[our_module]
    assert res.table.height == theirs.height
    for pb_col, our_col in pairs:
        mine = by_label(res, our_col)
        for pos, value in zip(theirs["position"], theirs[pb_col], strict=True):
            assert mine[str(pos)] == pytest.approx(value), (our_col, pos)


def test_per_sequence_quality_nonzero(both) -> None:
    ours, qc = both
    theirs = {q: c for q, c in qc.per_seq_quality.collect().iter_rows() if c}
    mine = {q: c for q, c in ours["Per sequence quality scores"].table.rows() if c}
    assert mine == theirs
