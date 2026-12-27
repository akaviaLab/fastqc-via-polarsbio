"""Helpers shared by the QC modules."""

from __future__ import annotations

from fastqc_pb.types import Status


def grade_high_is_bad(value: float, warn: float, error: float) -> Status:
    """Grade a value where higher is worse.

    Strict comparisons, as FastQC uses for N content, adapter content, per base
    sequence content, per sequence GC, overrepresented sequences and per tile quality.

    Parameters
    ----------
    value : float
        The module's summary value (e.g. the worst bin).
    warn : float
        Warn threshold from the limits.
    error : float
        Error threshold from the limits.

    Returns
    -------
    status : {"pass", "warn", "fail"}
        ``"fail"`` if ``value > error``, ``"warn"`` if ``value > warn``, else ``"pass"``.
    """
    if value > error:
        return "fail"
    if value > warn:
        return "warn"
    return "pass"


def grade_low_is_bad(value: float, warn: float, error: float) -> Status:
    """Grade a value where lower is worse.

    Strict comparisons, as FastQC uses for duplication and per base quality.
    (Per sequence quality uses ``<=``; that module handles it itself.)

    Parameters
    ----------
    value : float
        The module's summary value (e.g. the worst bin).
    warn : float
        Warn threshold from the limits.
    error : float
        Error threshold from the limits.

    Returns
    -------
    status : {"pass", "warn", "fail"}
        ``"fail"`` if ``value < error``, ``"warn"`` if ``value < warn``, else ``"pass"``.
    """
    if value < error:
        return "fail"
    if value < warn:
        return "warn"
    return "pass"


def phred_percentile(counts: dict[int, int], percentile: int) -> int:
    """FastQC's ``QualityCount.getPercentile`` for one position.

    With ``n = sum(counts.values())``, ``threshold = (n * percentile) // 100`` (integer
    arithmetic). Walk the scores in ascending order and take the first one where the
    cumulative count is ``>= threshold``.

    Example: scores {0: 1, 40: 1}, percentile 50 -> threshold 1 -> returns 0.

    Parameters
    ----------
    counts : dict of {int: int}
        Phred score -> number of bases at this position. Must not be empty.
    percentile : int
        0-100.

    Returns
    -------
    score : int
        The Phred score at that percentile.

    Raises
    ------
    ValueError
        ``counts`` is empty.
    """
    raise NotImplementedError
