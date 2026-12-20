"""Per base sequence content."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per base sequence content"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Base": pl.String,
        "G": pl.Float64,
        "A": pl.Float64,
        "T": pl.Float64,
        "C": pl.Float64,
    }
)


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Per base sequence content module.

    For each bin (:func:`~fastqc_pb.grouping.base_groups` of ``max_length``, ``cfg.nogroup``), sum
    the counts of each base over its positions. Each percentage is ``base / (G+A+T+C) * 100`` (N
    excluded); a bin with no ACGT gives 0.0 for all four.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`. One row per bin; ``Base`` is the
        :func:`~fastqc_pb.grouping.group_label` of the bin, ``G``/``A``/``T``/``C`` are percentages.

        ``status`` uses the largest ``|G - C|`` or ``|A - T|`` over all bins. ``"fail"``
        if it is > ``sequence.error``; ``"warn"`` if > ``sequence.warn``.
    """
    raise NotImplementedError
