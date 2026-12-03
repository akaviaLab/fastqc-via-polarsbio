"""End to end: pipeline.run + render_fastqc_data vs FastQC 0.12.1 goldens.

Statuses, columns, labels and row counts must match exactly; numbers within
helpers.fastqc_parser.TOLERANCES.
"""

from __future__ import annotations

import pytest

from fastqc_pb.pipeline import run
from fastqc_pb.report.fastqc_text import render_fastqc_data
from helpers.fastqc_parser import compare_modules, parse_fastqc_data
from helpers.synthetic import FILES

SYNTHETIC = [pytest.param("synthetic", f, f.split(".")[0], id=f.split(".")[0]) for f in FILES]
NFCORE = [
    pytest.param("nfcore", f, stem, id=stem, marks=pytest.mark.nfcore)
    for f, stem in [
        ("test_1.fastq.gz", "test_1"),
        ("test_2.fastq.gz", "test_2"),
        ("test2_1.fastq.gz", "test2_1"),
        ("test2_2.fastq.gz", "test2_2"),
        ("test_interleaved.fastq.gz", "test_interleaved"),
        ("test.paired_end.sorted.bam", "test.paired_end.sorted"),
    ]
]


@pytest.mark.parametrize(("source", "fname", "stem"), SYNTHETIC + NFCORE)
def test_parity(request, golden, source, fname, stem) -> None:
    data_dir = request.getfixturevalue(f"{source}_dir")
    ours = parse_fastqc_data(render_fastqc_data(run(data_dir / fname)))
    diffs = compare_modules(ours, golden(stem))
    assert not diffs, "\n".join(diffs)
