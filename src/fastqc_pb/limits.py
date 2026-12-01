"""QC thresholds in FastQC's ``limits.txt`` format."""

from __future__ import annotations

from importlib.resources import files
from pathlib import Path

#: ``Limits[module][level] -> value``; levels are ``"warn"``, ``"error"``, ``"ignore"``.
Limits = dict[str, dict[str, float]]

DEFAULT_LIMITS_FILE = files("fastqc_pb") / "data" / "limits.txt"

#: FastQC 0.12.1 defaults (same values as ``data/limits.txt``).
DEFAULT_LIMITS: Limits = {
    "duplication": {"ignore": 0, "warn": 70, "error": 50},
    "kmer": {"ignore": 1, "warn": 2, "error": 5},
    "n_content": {"ignore": 0, "warn": 5, "error": 20},
    "overrepresented": {"ignore": 0, "warn": 0.1, "error": 1},
    "quality_base": {"ignore": 0},
    "quality_base_lower": {"warn": 10, "error": 5},
    "quality_base_median": {"warn": 25, "error": 20},
    "sequence": {"ignore": 0, "warn": 10, "error": 20},
    "gc_sequence": {"ignore": 0, "warn": 15, "error": 30},
    "quality_sequence": {"ignore": 0, "warn": 27, "error": 20},
    "tile": {"ignore": 0, "warn": 5, "error": 10},
    "sequence_length": {"ignore": 0, "warn": 1, "error": 1},
    "adapter": {"ignore": 0, "warn": 5, "error": 10},
}


def parse_limits(text: str) -> Limits:
    """Parse limits-file text.

    Each non-blank line not starting with ``#`` is ``module<WS>level<WS>value``
    (any run of whitespace separates fields). Values are floats.

    Parameters
    ----------
    text : str
        Contents of a limits file.

    Returns
    -------
    limits : Limits
        Only the entries present in ``text``, e.g. ``{"adapter": {"warn": 3.0}}``.

    Raises
    ------
    ValueError
        A malformed line, or a level other than warn/error/ignore.
    """
    raise NotImplementedError


def load_limits(path: str | Path | None = None) -> Limits:
    """The limits to use for a run.

    Start from a deep copy of :data:`DEFAULT_LIMITS`; if ``path`` is given, parse it and
    override only the entries it contains (a user file may set a single threshold).

    Parameters
    ----------
    path : str or Path, optional
        A user limits file (FastQC ``--limits``), or ``None`` for the defaults only.

    Returns
    -------
    limits : Limits
        The merged limits. Never ``DEFAULT_LIMITS`` itself, so callers may mutate it.

    Raises
    ------
    FileNotFoundError
        ``path`` does not exist.
    ValueError
        Propagated from :func:`parse_limits`.
    """
    raise NotImplementedError


def is_ignored(limits: Limits, module_key: str) -> bool:
    """Whether a module is disabled.

    Parameters
    ----------
    limits : Limits
        Limits from :func:`load_limits`.
    module_key : str
        Limits key, e.g. ``"adapter"`` or ``"kmer"``.

    Returns
    -------
    ignored : bool
        ``True`` if ``limits[module_key]["ignore"]`` is non-zero; ``False`` if it is
        zero or missing.
    """
    raise NotImplementedError
