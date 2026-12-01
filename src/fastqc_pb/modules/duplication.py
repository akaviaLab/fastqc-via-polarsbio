"""Sequence Duplication Levels."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Sequence Duplication Levels"
COLUMNS = ["Duplication Level", "Percentage of total"]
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

    Estimates how many distinct sequences with ``dup_level`` copies there really were,
    given we only started tracking new sequences within the first ``count_at_limit``
    reads::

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
    """
    raise NotImplementedError


def level_slot(dup_level: int) -> int:
    """Index into :data:`LEVEL_LABELS`: 1-9 -> 0-8, 10-49 -> 9, 50-99 -> 10,
    100-499 -> 11, 500-999 -> 12, 1000-4999 -> 13, 5000-9999 -> 14, >=10000 -> 15."""
    raise NotImplementedError


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Duplication levels from ``tables.dup_counts``.

    1. ``collated[d]`` = how many distinct seqs occur exactly ``d`` times.
    2. For each ``d``: ``c = corrected_count(dup_count_at_limit, total_reads, d, collated[d])``.
       ``dedup_total += c``, ``raw_total += c * d``, and ``total_pct[level_slot(d)] += c * d``.
    3. ``Percentage of total`` = ``total_pct / raw_total * 100`` (16 rows, every slot).
    4. ``extra["Total Deduplicated Percentage"] = dedup_total / raw_total * 100``.

    Status uses that deduplicated percentage: ``"fail"`` if it is < ``duplication.error``;
    ``"warn"`` if < ``duplication.warn``.
    """
    raise NotImplementedError
