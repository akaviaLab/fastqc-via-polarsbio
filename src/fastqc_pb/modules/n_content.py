"""Per base N content."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per base N content"
COLUMNS = ["Base", "N-Count"]


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Percentage of N per bin: ``N / (A+C+G+T+N) * 100`` summed over the bin's positions.

    Bins from ``base_groups(max_length, cfg.nogroup)``. ``N-Count`` is a float (a
    percentage, despite the name).

    Status: ``"fail"`` if any bin is > ``n_content.error``; ``"warn"`` if > ``n_content.warn``.
    """
    raise NotImplementedError
