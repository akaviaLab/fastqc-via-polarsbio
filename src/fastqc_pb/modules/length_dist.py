"""Sequence Length Distribution."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Sequence Length Distribution"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Length": pl.String,
        "Count": pl.Float64,
    }
)


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Sequence Length Distribution module (histogram of read lengths).

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`.
        When every read has the same length: a single row, e.g. ``"150"`` -> ``3.0``.
        Otherwise, with ``lo``/``hi`` the min/max length:

        * the bin width is the smallest of 1, 2, 5, 10, 20, 50, 100, ... that splits
          ``hi - lo`` into fewer than 50 whole widths;
        * bins are aligned to multiples of the width, from the bin containing ``lo`` to
          the bin containing ``hi``; empty bins in between are included;
        * a bin is labelled by its single length when the width is 1, else
          ``"<first>-<last>"``. The last bin's ``<last>`` is capped at ``hi + 1``
          (yes, ``hi + 1``: FastQC's last label overshoots by one).

        Checked against FastQC 0.12.1: lengths 0..10 -> ``"0"``..``"10"``; 20..60 ->
        ``"20"``..``"60"``; 50..150 -> ``"50-54"``..``"145-149"``, ``"150-151"``;
        1..300 -> ``"0-9"``..``"290-299"``, ``"300-301"``; 5..309 -> ..., ``"300-309"``.

        ``status``: ``"fail"`` if ``sequence_length.error != 0`` and any read has length 0;
        ``"warn"`` if ``sequence_length.warn != 0`` and more than one length occurs.
    """
    raise NotImplementedError
