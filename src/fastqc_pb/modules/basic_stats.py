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

#: (unit, suffix), largest first. Below the smallest unit, ``n`` is written as ``"<n> bp"``.
SCALES = ((10**9, "Gbp"), (10**6, "Mbp"), (10**3, "kbp"))


def format_total_bases(n: int) -> str:
    """Format a base count as FastQC's Total Bases string.

    The suffix depends on the size of ``n``. Below ``1_000`` the count is written as is,
    e.g. ``"903 bp"``. Otherwise it is scaled by ``unit``: ``1_000`` (kbp) below
    ``1_000_000``, ``1_000_000`` (Mbp) below ``1_000_000_000``, else ``1_000_000_000``
    (Gbp). The scaled value is **truncated** (not rounded) to one decimal, i.e.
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
    for unit, suffix in SCALES:
        if n >= unit:
            whole, tenth = divmod(n // (unit // 10), 10)
            return f"{whole} {suffix}" if tenth == 0 else f"{whole}.{tenth} {suffix}"
    return f"{n} bp"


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
    total_bases = tables.pos_base.select("count").sum().item()
    gc_bases = (
        tables.pos_base.filter(pl.col("base").str.contains_any(["G", "C"]))
        .select(pl.col("count"))
        .sum()
        .item()
    )
    acgt_bases = (
        tables.pos_base.filter(pl.col("base").str.contains_any(["A", "C", "G", "T"]))
        .select(pl.col("count"))
        .sum()
        .item()
    )
    read_min = tables.read_hist.select(pl.col("length")).min().item()
    read_max = tables.read_hist.select(pl.col("length")).max().item()
    length_str_seq = f"{read_min}-{read_max}"
    if read_min == read_max:
        length_str_seq = f"{read_max}"
    return ModuleResult(
        name=NAME,
        status="pass",
        table=pl.DataFrame(
            [
                ["Filename", tables.filename],
                ["File type", "Conventional base calls"],
                ["Encoding", tables.encoding.name],
                ["Total Sequences", tables.total_reads],
                ["Total Bases", format_total_bases(total_bases)],
                ["Sequences flagged as poor quality", 0],
                ["Sequence length", length_str_seq],
                ["%GC", int(gc_bases * 100 / acgt_bases)],
            ],
            schema=SCHEMA,
            orient="row",
        ),
    )
