"""QC modules.

Every module file defines ``NAME`` (the FastQC module name), ``SCHEMA`` (the result table's
:class:`polars.Schema`; Adapter Content, whose columns depend on the adapter list, has
``schema(adapter_names)`` instead), and::

    compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult | None

with the same parameters everywhere (so they are documented only here):

Parameters
----------
tables : Tables
    Aggregates from ``aggregate.compute_tables``.
cfg : Config
    Run options (``cfg.nogroup`` for binning, adapter/contaminant paths, ...).
limits : Limits
    Thresholds from ``limits.load_limits``; each module reads its own keys.

Each module's ``Returns`` section describes its ``result`` (the table rows) and
how its ``status`` is decided. ``None`` means the module is not applicable and is
left out of the report. Only three modules do this: Per tile sequence quality, and, when
there are no bases at all, Per base sequence quality and Per sequence quality scores.
"""

from __future__ import annotations

from collections.abc import Callable

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

from . import (
    adapter_content,
    basic_stats,
    duplication,
    length_dist,
    n_content,
    overrepresented,
    per_base_content,
    per_base_quality,
    per_seq_gc,
    per_seq_quality,
    per_tile_quality,
)

ComputeFn = Callable[[Tables, Config, Limits], ModuleResult | None]

#: (FastQC module name, compute function, limits key or None), in FastQC 0.12.1 output order.
#: A module whose limits key has ``ignore != 0`` is skipped.
MODULE_ORDER: list[tuple[str, ComputeFn, str | None]] = [
    ("Basic Statistics", basic_stats.compute, None),
    ("Per base sequence quality", per_base_quality.compute, "quality_base"),
    ("Per tile sequence quality", per_tile_quality.compute, "tile"),
    ("Per sequence quality scores", per_seq_quality.compute, "quality_sequence"),
    ("Per base sequence content", per_base_content.compute, "sequence"),
    ("Per sequence GC content", per_seq_gc.compute, "gc_sequence"),
    ("Per base N content", n_content.compute, "n_content"),
    ("Sequence Length Distribution", length_dist.compute, "sequence_length"),
    ("Sequence Duplication Levels", duplication.compute, "duplication"),
    ("Overrepresented sequences", overrepresented.compute, "overrepresented"),
    ("Adapter Content", adapter_content.compute, "adapter"),
]


def run_all(tables: Tables, cfg: Config, limits: Limits) -> list[ModuleResult]:
    """Run every module in :data:`MODULE_ORDER`.

    Skip modules whose ``compute`` returns ``None``, and modules that are ignored: those
    with a limits key whose ``"ignore"`` level is truthy. Modules with no limits key
    (``None``) are never ignored.

    Parameters
    ----------
    tables : Tables
        Aggregates from ``compute_tables``.
    cfg : Config
        Run options.
    limits : Limits
        Thresholds from ``load_limits``.

    Returns
    -------
    results : list of ModuleResult
        The reported modules' results, in FastQC order.
    """
    raise NotImplementedError
