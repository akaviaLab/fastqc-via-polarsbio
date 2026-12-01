"""Per tile sequence quality."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per tile sequence quality"
COLUMNS = ["Tile", "Base", "Mean"]


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult | None:
    """Per tile sequence quality.

    For each tile and bin (``base_groups(max_length, cfg.nogroup)``): the tile's mean Phred
    over the bin (``sum_qchar / n - offset``). Then, per bin, subtract the average of those
    tile means.

    Returns
    -------
    result : ModuleResult or None
        ``None`` when ``tables.tile_pos_qual`` is empty (FastQC omits the module).
        Otherwise ``name=NAME``, ``columns=COLUMNS``; ``Mean`` is the deviation (negative =
        worse than average). Rows are sorted by tile (numerically when every tile is an
        integer), then by bin. ``Tile`` is a string, ``Base`` a group label, ``Mean`` a float.

        ``status``: ``max_deviation`` = the largest ``-Mean`` (how far a tile falls *below*
        average). ``"fail"`` if it is > ``tile.error``; ``"warn"`` if > ``tile.warn``.
    """
    raise NotImplementedError
