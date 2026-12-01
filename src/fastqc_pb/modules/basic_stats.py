"""Basic Statistics."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Basic Statistics"
COLUMNS = ["Measure", "Value"]


def format_total_bases(n: int) -> str:
    """FastQC's Total Bases string.

    ``< 1_000`` -> ``"903 bp"``; ``< 1e6`` -> kbp; ``< 1e9`` -> Mbp; else Gbp.
    Scaled values get one decimal, and a trailing ``.0`` is dropped:
    3_000 -> ``"3 kbp"``, 1_414_000 -> ``"1.4 Mbp"``.
    """
    raise NotImplementedError


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Always ``"pass"``. Rows (both columns are strings), in this order:

    ======================================  =============================================
    Filename                                ``tables.filename``
    File type                               ``Conventional base calls``
    Encoding                                ``tables.encoding.name``
    Total Sequences                         ``total_reads``
    Total Bases                             :func:`format_total_bases` of the summed lengths
    Sequences flagged as poor quality       ``0``
    Sequence length                         ``"min-max"``, or ``"max"`` when all lengths are equal
    %GC                                     ``(G+C) * 100 // (A+C+G+T)`` (integer; N excluded)
    ======================================  =============================================
    """
    raise NotImplementedError
