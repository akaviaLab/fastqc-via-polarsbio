"""Sequence Duplication Levels."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Sequence Duplication Levels"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Duplication Level": pl.String,
        "Percentage of total": pl.Float64,
    }
)
LEVEL_LABELS = [
    "1",
    "2",
    "3",
    "4",
    "5",
    "6",
    "7",
    "8",
    "9",
    ">10",
    ">50",
    ">100",
    ">500",
    ">1k",
    ">5k",
    ">10k+",
]


def corrected_count(
    count_at_limit: int, total_count: int, dup_level: int, n_observed: int
) -> float:
    """FastQC's ``DuplicationLevel.getCorrectedCount``.

    Corrects for sequences we never tracked because they first appeared after the
    unique limit was reached::

        if count_at_limit == total_count: return n_observed
        if total_count - n_observed < count_at_limit: return n_observed
        p_not = 1.0
        limit_of_caring = 1 - n_observed / (n_observed + 0.01)
        for i in range(count_at_limit):
            p_not *= ((total_count - i) - dup_level) / (total_count - i)
            if p_not < limit_of_caring:
                p_not = 0.0
                break
        return n_observed / (1 - p_not)

    Parameters
    ----------
    count_at_limit : int
        ``Tables.read_count_at_dup_limit`` (FastQC's ``countAtUniqueLimit``).
    total_count : int
        ``Tables.total_reads``.
    dup_level : int
        The duplication level ``d`` (copies per sequence).
    n_observed : int
        How many tracked distinct sequences occur exactly ``d`` times.

    Returns
    -------
    corrected : float
        Estimated true number of distinct sequences with ``d`` copies
        (``>= n_observed``).
    """
    raise NotImplementedError


def level_slot(dup_level: int) -> int:
    """Map a duplication level to its row in :data:`LEVEL_LABELS`.

    Parameters
    ----------
    dup_level : int
        Copies per sequence (>= 1).

    Returns
    -------
    slot : int
        1-9 -> 0-8, 10-49 -> 9, 50-99 -> 10, 100-499 -> 11, 500-999 -> 12,
        1000-4999 -> 13, 5000-9999 -> 14, >= 10000 -> 15.
    """
    raise NotImplementedError


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Sequence Duplication Levels module from ``tables.dup_counts``.

    1. ``collated[d]`` = how many distinct seqs occur exactly ``d`` times.
    2. For each ``d``:
       ``c = corrected_count(read_count_at_dup_limit, total_reads, d, collated[d])``.
       ``dedup_total += c``, ``raw_total += c * d``, and ``total_pct[level_slot(d)] += c * d``.
    3. ``Percentage of total`` = ``total_pct / raw_total * 100``.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`. 16 rows, one per :data:`LEVEL_LABELS`
        entry (all slots, including zeros).
        ``extra["Total Deduplicated Percentage"] = dedup_total / raw_total * 100``.

        ``status`` uses that deduplicated percentage: ``"fail"`` if it is
        < ``duplication.error``; ``"warn"`` if < ``duplication.warn``.
    """
    raise NotImplementedError
