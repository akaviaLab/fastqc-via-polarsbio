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

    Parameters
    ----------
    n : int
        Total number of bases.

    Returns
    -------
    text : str
        The formatted value, e.g. ``"1.4 Mbp"``.
    """
    raise NotImplementedError


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Basic Statistics.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, ``columns=COLUMNS``, status always ``"pass"``. The table has
        these rows, in this order (both columns are strings):

        ======================================  ===========================================
        Filename                                ``tables.filename``
        File type                               ``Conventional base calls``
        Encoding                                ``tables.encoding.name``
        Total Sequences                         ``total_reads``
        Total Bases                             :func:`format_total_bases` of summed lengths
        Sequences flagged as poor quality       ``0``
        Sequence length                         ``"min-max"``, or ``"max"`` if all equal
        %GC                                     ``(G+C) * 100 // (A+C+G+T)`` (int; N excluded)
        ======================================  ===========================================
    """
    raise NotImplementedError
