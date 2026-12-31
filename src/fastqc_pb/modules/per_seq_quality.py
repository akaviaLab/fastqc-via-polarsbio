"""Per sequence quality scores."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per sequence quality scores"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Quality": pl.Int64,
        "Count": pl.Float64,
    }
)


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult | None:
    """Compute the Per sequence quality scores module (histogram of per-read mean quality).

    A read's quality is ``mean_qchar - offset``, where ``mean_qchar`` is already floored.
    Length-0 reads are excluded.

    Returns
    -------
    result : ModuleResult or None
        ``None`` when ``tables.max_length`` is 0, i.e. there are no reads or only
        zero-length ones (FastQC omits the module). Otherwise ``name=NAME``, table schema
        :data:`SCHEMA`. Rows cover **every** integer from the minimum to the maximum
        quality seen, with ``0.0`` for gaps.

        ``status`` uses the mode (the most frequent quality; on a tie, the lowest one
        wins). ``"fail"`` if mode **<=** ``quality_sequence.error``; ``"warn"`` if mode
        **<=** ``quality_sequence.warn``.
    """
    raise NotImplementedError
