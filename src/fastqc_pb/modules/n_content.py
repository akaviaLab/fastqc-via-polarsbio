"""Per base N content."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per base N content"
COLUMNS = ["Base", "N-Count"]


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Per base N content module.

    For each bin (``base_groups(max_length, cfg.nogroup)``): ``N / (A+C+G+T+N) * 100``,
    with counts summed over the bin's positions.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, ``columns=COLUMNS``. One row per bin; ``Base`` is a group
        label, ``N-Count`` a float (a percentage, despite the name).

        ``status``: ``"fail"`` if any bin is > ``n_content.error``; ``"warn"`` if >
        ``n_content.warn``.
    """
    raise NotImplementedError
