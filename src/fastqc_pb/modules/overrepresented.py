"""Overrepresented sequences."""

from __future__ import annotations

from fastqc_pb.adapters import Adapter
from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Overrepresented sequences"
COLUMNS = ["Sequence", "Count", "Percentage", "Possible Source"]


def find_contaminant(seq: str, contaminants: list[Adapter]) -> str:
    """FastQC's ``ContaminentFinder.findContaminantHit`` (simplified).

    A hit is: the query (or its reverse complement) is a substring of a contaminant,
    or vice versa (100% over the shorter length). Otherwise the best ungapped
    overlap of >= 20bp with at most 1 mismatch. The best hit is the longest overlap,
    then the fewest mismatches, then the first in list order.

    Parameters
    ----------
    seq : str
        The overrepresented sequence.
    contaminants : list of Adapter
        From ``read_named_sequences(cfg.contaminants_path or DEFAULT_CONTAMINANTS_FILE)``.

    Returns
    -------
    source : str
        ``"<name> (<pct>% over <len>bp)"`` for the best hit (``pct`` is the integer
        identity percentage), or ``"No Hit"``.
    """
    raise NotImplementedError


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Overrepresented sequences.

    Keep the sequences in ``dup_counts`` with
    ``count / total_reads * 100 > overrepresented.warn``.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, ``columns=COLUMNS``. Rows sorted by count descending (ties:
        sequence ascending). ``Count`` is an int, ``Percentage`` a float, and
        ``Possible Source`` comes from :func:`find_contaminant` with
        ``read_named_sequences(cfg.contaminants_path or DEFAULT_CONTAMINANTS_FILE)``. The
        table may be empty; the module is still reported.

        ``status``: ``"fail"`` if the top percentage is > ``overrepresented.error``;
        ``"warn"`` if any row exists; ``"pass"`` when empty.
    """
    raise NotImplementedError
