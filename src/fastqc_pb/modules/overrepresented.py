"""Overrepresented sequences."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Overrepresented sequences"
#: Column names (FastQC header order) and dtypes of the result table.
SCHEMA = pl.Schema(
    {
        "Sequence": pl.String,
        "Count": pl.Int64,
        "Percentage": pl.Float64,
        "Possible Source": pl.String,
    }
)


def find_contaminant(seq: str, contaminants: pl.DataFrame) -> str:
    """FastQC's ``ContaminentFinder.findContaminantHit`` (simplified).

    A hit is: the query (or its reverse complement) is a substring of a contaminant,
    or vice versa (100% over the shorter length). Otherwise the best ungapped
    overlap of >= 20bp with at most 1 mismatch. The best hit is the longest overlap,
    then the fewest mismatches, then the first in list order.

    Parameters
    ----------
    seq : str
        The overrepresented sequence.
    contaminants : polars.DataFrame
        From ``read_named_sequences(cfg.contaminants_path)``: columns ``name`` and
        ``seq`` (:data:`~fastqc_pb.adapters.NAMED_SEQUENCES_SCHEMA`). "First in list
        order" means first by row.

    Returns
    -------
    source : str
        ``"<name> (<pct>% over <len>bp)"`` for the best hit (``pct`` is the integer
        identity percentage), or ``"No Hit"``.
    """
    raise NotImplementedError


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Overrepresented sequences module.

    Keep the sequences in ``dup_counts`` with
    ``count / total_reads * 100 > overrepresented.warn``.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :data:`SCHEMA`. Rows sorted by count descending (ties:
        sequence ascending). ``Possible Source`` comes from :func:`find_contaminant` with
        ``read_named_sequences(cfg.contaminants_path)``. The
        table may be empty; the module is still reported.

        ``status``: ``"fail"`` if the top percentage is > ``overrepresented.error``;
        ``"warn"`` if any row exists; ``"pass"`` when empty.
    """
    raise NotImplementedError
