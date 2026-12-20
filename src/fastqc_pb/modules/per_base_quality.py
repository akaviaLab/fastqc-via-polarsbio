"""Per base sequence quality."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per base sequence quality"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Base": pl.String,
        "Mean": pl.Float64,
        "Median": pl.Float64,
        "Lower Quartile": pl.Float64,
        "Upper Quartile": pl.Float64,
        "10th Percentile": pl.Float64,
        "90th Percentile": pl.Float64,
    }
)


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Per base sequence quality module.

    Phred = ``qchar - tables.encoding.offset``. For each **position**: the mean, plus percentiles
    50/25/75/10/90 from :func:`~fastqc_pb.modules._common.phred_percentile`. A bin's value is the
    plain average of its positions' values (FastQC does this, not a pooled percentile), with two
    FastQC 0.12.1 rules (checked with ``javap``):

    * **Mean**: average over the bin's positions that have at least 1 base
      (0.0 if none).
    * **Percentiles**: average over the bin's positions with **more than 100** bases.
      If no position in the bin has > 100 bases, the value is ``NaN``. So files with
      <= 100 reads have NaN in every percentile column.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`. One row per bin from
        :func:`~fastqc_pb.grouping.base_groups` of ``max_length``, ``cfg.nogroup``; ``Base`` is
        :func:`~fastqc_pb.grouping.group_label` of the bin's ``(start, end)``.

        ``status``: ``"fail"`` if any bin has lower quartile < ``quality_base_lower.error``
        or median < ``quality_base_median.error``; ``"warn"`` likewise with the warn
        thresholds; otherwise ``"pass"``. NaN values are skipped.
    """
    raise NotImplementedError
