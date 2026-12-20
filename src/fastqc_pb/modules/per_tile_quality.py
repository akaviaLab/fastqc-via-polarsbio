"""Per tile sequence quality."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per tile sequence quality"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Tile": pl.Int64,
        "Base": pl.String,
        "Mean": pl.Float64,
    }
)


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult | None:
    """Compute the Per tile sequence quality module.

    FastQC 0.12.1's ``PerTileQualityScores.getPercentages`` (checked with ``javap`` and
    exactly against the goldens):

    1. Bins: :func:`~fastqc_pb.grouping.base_groups` of ``L``, ``cfg.nogroup``, with ``L`` = the
       highest position in ``tile_pos_qual``.
    2. Per tile and position with data: ``m[t, p] = sum_qchar / count - offset``.
    3. Per tile and bin: ``v[t, bin]`` = plain average of ``m[t, p]`` over the bin's
       positions **where that tile has data**; ``0.0`` if it has none in that bin.
    4. Per bin: ``avg[bin]`` = mean of ``v[t, bin]`` over **all** tiles (zeros included).
    5. ``Mean`` = ``v[t, bin] - avg[bin]``, for every tile and every bin.

    Returns
    -------
    result : ModuleResult or None
        ``None`` when ``tables.tiles_disabled`` or ``tables.tile_pos_qual`` is empty
        (FastQC omits the module). Otherwise ``name=NAME``, table schema :data:`SCHEMA`, one row per
        tile x bin, sorted by tile then bin; ``Mean`` is the deviation (negative = worse
        than average). ``Base`` is the :func:`~fastqc_pb.grouping.group_label` of the bin.

        ``status``: ``max_deviation`` = the largest ``-Mean`` (how far a tile falls *below*
        average). ``"fail"`` if it is > ``tile.error``; ``"warn"`` if > ``tile.warn``.
    """
    raise NotImplementedError
