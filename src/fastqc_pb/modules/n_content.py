"""Per base N content."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per base N content"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Base": pl.String,
        "N-Count": pl.Float64,
    }
)


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Per base N content module.

    For each bin (:func:`~fastqc_pb.grouping.base_groups` of ``max_length``, ``cfg.nogroup``):
    ``N / (A+C+G+T+N) * 100``, with counts summed over the bin's positions.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`. One row per bin; ``Base`` is the
        :func:`~fastqc_pb.grouping.group_label` of the bin, ``N-Count`` a percentage (despite the
        name).

        ``status``: ``"fail"`` if any bin is > ``n_content.error``; ``"warn"`` if >
        ``n_content.warn``.
    """
    raise NotImplementedError
