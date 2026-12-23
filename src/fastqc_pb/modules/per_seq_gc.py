"""Per sequence GC content."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per sequence GC content"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "GC Content": pl.Int64,
        "Count": pl.Float64,
    }
)


def gc_model(read_length: int) -> list[list[tuple[int, float]]]:
    """FastQC's ``GCModel``: how a read with ``g`` G/C bases spreads over % bins.

    A read with ``g`` G/C bases out of ``L`` covers a percentage *range*, not a point.
    This smooths the jagged histograms short reads would otherwise produce.

    The range is ``g`` widened by half a base on each side and clamped to ``0..L``,
    converted to percent of ``L``. Both ends are then rounded to whole percents, and every
    bin between them (inclusive) belongs to ``g``. Neighbouring values of ``g`` can share a
    bin; a bin shared by ``k`` values of ``g`` gets weight ``1 / k`` in each of them.

    Rounding is Java's ``Math.round`` (halves round up), **not** Python's ``round``
    (halves round to even). The weights for one ``g`` do **not** sum to 1.
    Checked against FastQC 0.12.1:

    * ``L=10, g=3``: bins 25..35, weight 0.5 at 25 and 35, 1.0 for 26..34 (sum 10)
    * ``L=7, g=2``: bins 21..36, weight 0.5 at 21 and 36, 1.0 between (sum 15)
    * ``L=100, g=50``: bins 50 and 51, weight 0.5 each (sum 1)

    Parameters
    ----------
    read_length : int
        Read length ``L`` (> 0).

    Returns
    -------
    model : list of list of tuple of (int, float)
        ``model[g]`` is a list of ``(percent_bin, weight)`` pairs, for each ``g``
        in ``0..read_length``, in ascending ``percent_bin`` order (0-100).
    """
    raise NotImplementedError


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Per sequence GC content module.

    Each read in ``read_hist`` adds ``count * weight`` to the bins from
    ``gc_model(length)[gc_count]``. Length-0 reads are skipped.
    (FastQC trims reads >1000bp to a multiple of 1000 first. That is not replicated,
    because ``read_hist`` has whole-read GC; the goldens' tolerance absorbs it.)

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`. 101 rows, ``GC Content``
        0..100.

        ``status``: fit a normal distribution to the histogram. Its mean is the mode bin,
        refined by FastQC's averaging around the mode; its sd comes from the histogram.
        Scale it to the total count. ``deviation_percent`` = ``sum |observed - theoretical|
        / total * 100``. ``"fail"`` if it is > ``gc_sequence.error``; ``"warn"`` if >
        ``gc_sequence.warn``.
    """
    raise NotImplementedError
