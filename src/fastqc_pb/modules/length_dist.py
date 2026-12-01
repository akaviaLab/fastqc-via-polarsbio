"""Sequence Length Distribution."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Sequence Length Distribution"
COLUMNS = ["Length", "Count"]


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Sequence Length Distribution: histogram of read lengths.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, ``columns=COLUMNS``. When every read has the same length,
        a single row, e.g. ``"150"`` -> ``3.0``. Otherwise FastQC bins lengths between
        min and max into labels like ``"35-39"``, including empty bins. Match FastQC 0.12.1
        (``SequenceLengthDistribution``); the parity goldens check it. ``Length`` is a
        string and ``Count`` a float.

        ``status``: ``"fail"`` if ``sequence_length.error != 0`` and any read has length 0;
        ``"warn"`` if ``sequence_length.warn != 0`` and more than one length occurs.
    """
    raise NotImplementedError
