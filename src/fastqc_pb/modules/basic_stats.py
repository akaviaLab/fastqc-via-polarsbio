"""Basic Statistics."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Basic Statistics"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Measure": pl.String,
        "Value": pl.String,
    }
)


def format_total_bases(n: int) -> str:
    """FastQC's Total Bases string.

    ``< 1_000`` -> ``"903 bp"``; ``< 1e6`` -> kbp; ``< 1e9`` -> Mbp; else Gbp.
    Scaled values are **truncated** (not rounded) to one decimal, i.e.
    ``(n // (unit // 10)) / 10``, and a trailing ``.0`` is dropped. Checked against
    FastQC 0.12.1: 999 -> ``"999 bp"``, 1_000 -> ``"1 kbp"``, 1_500 -> ``"1.5 kbp"``,
    1_999 -> ``"1.9 kbp"``, 3_000 -> ``"3 kbp"``, 1_000_000 -> ``"1 Mbp"``,
    1_050_000 -> ``"1 Mbp"``, 1_414_000 -> ``"1.4 Mbp"``.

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
    """Compute the Basic Statistics module.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`, status always ``"pass"``. The table has
        these rows, in this order:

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
