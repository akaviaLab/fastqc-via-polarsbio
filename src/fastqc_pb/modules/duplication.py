"""Sequence Duplication Levels."""

from __future__ import annotations

import math
from bisect import bisect_right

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
#: ``(lower bound, label)`` per result row, in row order: a duplication level ``d`` belongs
#: to the last row whose lower bound is ``<= d``. As in FastQC 0.12.1, ``">50"`` and up are
#: strict (50 copies is ``">10"``), but ``">10"`` includes 10.
LEVELS: list[tuple[int, str]] = [
    (1, "1"),
    (2, "2"),
    (3, "3"),
    (4, "4"),
    (5, "5"),
    (6, "6"),
    (7, "7"),
    (8, "8"),
    (9, "9"),
    (10, ">10"),
    (51, ">50"),
    (101, ">100"),
    (501, ">500"),
    (1001, ">1k"),
    (5001, ">5k"),
    (10001, ">10k+"),
]
#: The row labels (``Duplication Level`` column), in row order.
LEVEL_LABELS = [label for _, label in LEVELS]


def corrected_count(
    count_at_limit: int, total_count: int, dup_level: int, n_observed: int
) -> float:
    """Estimate how many distinct sequences have ``d`` copies, including untracked ones.

    FastQC's ``DuplicationLevel.getCorrectedCount``. Only sequences that first appear
    within the first ``M = count_at_limit`` reads are tracked, so a sequence with ``d``
    copies among all ``N = total_count`` reads is missed when none of its copies fall
    in those first ``M``. Treating read order as random, that happens with probability

        ``p_miss = C(N - d, M) / C(N, M)``,

    i.e. the product over ``j = 0 .. d-1`` of ``(N - M - j) / (N - j)``. Each tracked
    sequence then stands for ``1 / (1 - p_miss)`` real ones, so the estimate is
    ``n_observed / (1 - p_miss)``.

    Special cases, as in FastQC:

    * No correction (return ``n_observed``) when the limit was never reached
      (``M == N``), or when ``N - n_observed < M``.
    * No correction either when ``p_miss`` is below
      ``1 - n_observed / (n_observed + 0.01)``: it would add less than 0.01 sequences.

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
    if count_at_limit == total_count:
        return float(n_observed)
    if total_count - n_observed < count_at_limit:
        return float(n_observed)
    # FastQC multiplies the M factors (N - i - d) / (N - i) and stops once the product is
    # below the cut-off. These d factors give the same product, and as FastQC's running
    # product only shrinks, checking the cut-off once at the end decides the same.
    p_miss = math.prod(
        (total_count - count_at_limit - j) / (total_count - j) for j in range(dup_level)
    )
    if p_miss < 1 - n_observed / (n_observed + 0.01):
        return float(n_observed)
    return n_observed / (1 - p_miss)


def level_slot(dup_level: int) -> int:
    """Map a duplication level to its row in :data:`LEVELS` / :data:`LEVEL_LABELS`.

    Parameters
    ----------
    dup_level : int
        Copies per sequence (>= 1).

    Returns
    -------
    slot : int
        1-9 -> 0-8, 10-50 -> 9, 51-100 -> 10, 101-500 -> 11, 501-1000 -> 12,
        1001-5000 -> 13, 5001-10000 -> 14, >= 10001 -> 15.

    Raises
    ------
    ValueError
        ``dup_level`` is less than 1.
    """
    if dup_level < 1:
        msg = f"duplication level must be >= 1, got {dup_level}"
        raise ValueError(msg)
    return bisect_right(LEVELS, dup_level, key=lambda level: level[0]) - 1


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Sequence Duplication Levels module from ``tables.dup_counts``.

    For each duplication level ``d`` seen among the tracked sequences, estimate the true
    number of distinct sequences with ``d`` copies with :func:`corrected_count` (from
    ``read_count_at_dup_limit``, ``total_reads`` and the observed number). Those
    sequences account for that estimate times ``d`` reads. Everything below uses these
    estimates, not the raw counts.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`. 16 rows, one per :data:`LEVEL_LABELS`
        entry (all slots, including zeros). ``Percentage of total`` is the share of all
        reads (as a percentage) whose sequence's level falls in that slot
        (:func:`level_slot`).
        ``extra["Total Deduplicated Percentage"]`` is the number of distinct sequences as
        a percentage of the number of reads.

        ``status`` uses that deduplicated percentage: ``"fail"`` if it is
        < ``duplication.error``; ``"warn"`` if < ``duplication.warn``.
    """
    distinct = 0.0
    slot_reads = [0.0] * len(LEVELS)
    for level, n_observed in tables.dup_counts["count"].value_counts(name="n").iter_rows():
        corrected = corrected_count(
            tables.read_count_at_dup_limit, tables.total_reads, level, n_observed
        )
        distinct += corrected
        slot_reads[level_slot(level)] += corrected * level

    total = sum(slot_reads)
    dedup = distinct / total * 100 if total else 100.0
    warn, error = limits["duplication"]["warn"], limits["duplication"]["error"]
    status = "fail" if dedup < error else "warn" if dedup < warn else "pass"

    table = pl.DataFrame(
        {"Duplication Level": LEVEL_LABELS, "Percentage of total": slot_reads}, schema=SCHEMA
    ).with_columns(pl.col("Percentage of total") / total * 100)
    return ModuleResult(NAME, status, table, {"Total Deduplicated Percentage": dedup})
