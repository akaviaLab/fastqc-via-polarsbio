"""Per base sequence content."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per base sequence content"
COLUMNS = ["Base", "G", "A", "T", "C"]


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Per base sequence content module.

    For each bin (``base_groups(max_length, cfg.nogroup)``), sum the counts of each base
    over its positions. Each percentage is ``base / (G+A+T+C) * 100`` (N excluded); a bin
    with no ACGT gives 0.0 for all four.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, ``columns=COLUMNS``. One row per bin; ``Base`` is a group
        label, ``G``/``A``/``T``/``C`` are floats.

        ``status`` uses the largest ``|G - C|`` or ``|A - T|`` over all bins. ``"fail"``
        if it is > ``sequence.error``; ``"warn"`` if > ``sequence.warn``.
    """
    raise NotImplementedError
