"""Adapter Content."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Adapter Content"


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Cumulative % of reads containing each adapter at or before each position.

    Columns: ``["Position", *adapter names in list order]`` (the adapters come from
    ``load_adapters(cfg.adapters_path)``; ``adapter_pos`` holds the same names).

    Per position ``p`` and adapter: ``reads with first_pos <= p / total_reads * 100``.
    Positions run from ``1`` to ``max_length - longest_adapter_len + 1`` and are binned
    with ``base_groups`` of that span. A bin's value is the mean of its positions.
    When that span is <= 0 (all reads shorter than the adapters), the table has
    no rows.

    Status: ``"fail"`` if any value is > ``adapter.error``; ``"warn"`` if > ``adapter.warn``.
    """
    raise NotImplementedError
