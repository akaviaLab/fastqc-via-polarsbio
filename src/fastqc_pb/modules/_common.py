"""Helpers shared by the QC modules."""

from __future__ import annotations

from fastqc_pb.types import Status


def grade_high_is_bad(value: float, warn: float, error: float) -> Status:
    """``"fail"`` if ``value > error``, ``"warn"`` if ``value > warn``, else ``"pass"``.

    Strict comparisons, as FastQC uses for N content, adapter content, per base
    sequence content, per sequence GC, overrepresented sequences and per tile quality.
    """
    raise NotImplementedError


def grade_low_is_bad(value: float, warn: float, error: float) -> Status:
    """``"fail"`` if ``value < error``, ``"warn"`` if ``value < warn``, else ``"pass"``.

    Strict comparisons, as FastQC uses for duplication and per base quality.
    (Per sequence quality uses ``<=``; that module handles it itself.)
    """
    raise NotImplementedError


def phred_percentile(counts: dict[int, int], percentile: int) -> int:
    """FastQC's ``QualityCount.getPercentile`` for one position.

    ``counts`` maps Phred score -> number of bases. With ``n = sum(counts)``,
    ``threshold = (n * percentile) // 100`` (integer arithmetic). Walk the scores in
    ascending order and return the first one where the cumulative count is
    ``>= threshold``.

    Example: scores {0: 1, 40: 1}, percentile 50 -> threshold 1 -> returns 0.
    """
    raise NotImplementedError
