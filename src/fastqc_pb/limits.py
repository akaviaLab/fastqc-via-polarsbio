"""QC thresholds in FastQC's ``limits.txt`` format."""

from __future__ import annotations

import copy
from importlib.resources import files
from pathlib import Path

#: ``Limits[module][level] -> value``; levels are ``"warn"``, ``"error"``, ``"ignore"``.
Limits = dict[str, dict[str, float | bool]]

DEFAULT_LIMITS_FILE = files("fastqc_pb") / "data" / "limits.txt"

#: Valid values for the second field of a limits line.
LEVELS = ("warn", "error", "ignore")

#: FastQC 0.12.1 defaults (same values as ``data/limits.txt``).
DEFAULT_LIMITS: Limits = {
    "duplication": {"ignore": False, "warn": 70, "error": 50},
    "kmer": {"ignore": True, "warn": 2, "error": 5},
    "n_content": {"ignore": False, "warn": 5, "error": 20},
    "overrepresented": {"ignore": False, "warn": 0.1, "error": 1},
    "quality_base": {"ignore": False},
    "quality_base_lower": {"warn": 10, "error": 5},
    "quality_base_median": {"warn": 25, "error": 20},
    "sequence": {"ignore": False, "warn": 10, "error": 20},
    "gc_sequence": {"ignore": False, "warn": 15, "error": 30},
    "quality_sequence": {"ignore": False, "warn": 27, "error": 20},
    "tile": {"ignore": False, "warn": 5, "error": 10},
    "sequence_length": {"ignore": False, "warn": 1, "error": 1},
    "adapter": {"ignore": False, "warn": 5, "error": 10},
}


def load_limits(file_limit_path: str | Path | None = None) -> Limits:
    """Load the limits to use for a run.

    Start from a deep copy of :data:`DEFAULT_LIMITS`; if ``file_limit_path`` is given,
    parse it and override only the entries it contains (a user file may set a single
    threshold, leaving the module's other levels at their defaults).

    File format: each non-blank line not starting with ``#`` is
    ``module<WS>level<WS>value`` (any run of whitespace separates fields). ``warn`` and
    ``error`` values are floats; ``ignore`` is a flag stored as ``bool``, written in the
    file as ``0``/``1`` (any number; non-zero means ``True``).

    Parameters
    ----------
    file_limit_path : str or Path, optional
        A user limits file (FastQC ``--limits``), or ``None`` for the defaults only.

    Returns
    -------
    limits : Limits
        The merged limits. Never ``DEFAULT_LIMITS`` itself, so callers may mutate it.

    Raises
    ------
    FileNotFoundError
        ``file_limit_path`` does not exist.
    ValueError
        A malformed line (not exactly three fields, or a non-numeric value), a level
        other than warn/error/ignore, or a key that isn't in :data:`DEFAULT_LIMITS`.
    """
    limits = copy.deepcopy(DEFAULT_LIMITS)
    if file_limit_path is None:
        return limits
    with Path(file_limit_path).open() as limit_fh:
        for line_no, raw in enumerate(limit_fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            where = f"{file_limit_path}:{line_no}"
            fields = line.split()
            if len(fields) != 3:  # noqa: PLR2004
                msg = f"{where}: expected 3 fields (module level value), got {line!r}"
                raise ValueError(msg)
            key, level, raw_value = fields
            if key not in DEFAULT_LIMITS:
                msg = f"{where}: unknown module {key!r}"
                raise ValueError(msg)
            if level not in LEVELS:
                msg = f"{where}: level must be one of {', '.join(LEVELS)}, not {level!r}"
                raise ValueError(msg)
            try:
                value = float(raw_value)
            except ValueError:
                msg = f"{where}: value {raw_value!r} is not a number"
                raise ValueError(msg) from None
            limits[key][level] = bool(value) if level == "ignore" else value
    return limits


def is_ignored(limits: Limits, module_key: str) -> bool:
    """Whether a module is disabled.

    Parameters
    ----------
    limits : Limits
        Limits from :func:`load_limits`.
    module_key : str
        Limits key, e.g. ``"adapter"`` or ``"kmer"``.

    This function really looks unnecessary

    Returns
    -------
    ignored : bool
        ``True`` if ``limits[module_key]["ignore"]`` is True; ``False`` if it is
        False or missing.
    """
    return limits[module_key].get("ignore", False)  # pyright: ignore[reportReturnType]
