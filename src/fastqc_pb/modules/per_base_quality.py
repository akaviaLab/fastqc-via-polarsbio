"""Per base sequence quality."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per base sequence quality"
COLUMNS = [
    "Base",
    "Mean",
    "Median",
    "Lower Quartile",
    "Upper Quartile",
    "10th Percentile",
    "90th Percentile",
]


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Per base sequence quality module.

    Phred = ``qchar - tables.encoding.offset``. For each **position**: the mean, plus
    percentiles 50/25/75/10/90 from ``_common.phred_percentile``. A bin's value is the
    plain average of its positions' values (FastQC does this, not a pooled percentile),
    with two FastQC 0.12.1 rules (checked with ``javap``):

    * **Mean**: average over the bin's positions that have at least 1 base
      (0.0 if none).
    * **Percentiles**: average over the bin's positions with **more than 100** bases.
      If no position in the bin has > 100 bases, the value is ``NaN``. So files with
      <= 100 reads have NaN in every percentile column.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, ``columns=COLUMNS``. One row per bin from
        ``base_groups(max_length, cfg.nogroup)``; ``Base`` is ``group_label(start, end)``,
        the other columns are floats.

        ``status``: ``"fail"`` if any bin has lower quartile < ``quality_base_lower.error``
        or median < ``quality_base_median.error``; ``"warn"`` likewise with the warn
        thresholds; otherwise ``"pass"``. NaN values are skipped.
    """
    raise NotImplementedError
