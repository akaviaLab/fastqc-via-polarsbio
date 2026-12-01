"""Per sequence GC content."""

from __future__ import annotations

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Per sequence GC content"
COLUMNS = ["GC Content", "Count"]


def gc_model(read_length: int) -> list[list[tuple[int, float]]]:
    """FastQC's ``GCModel``: how a read with ``g`` G/C bases spreads over % bins.

    Short reads cover a percentage *range* ``[(g-0.5)/L, (g+0.5)/L]`` (clipped to
    ``[0, 1]``), not a point, and FastQC splits the count over the integer bins in that
    range. This smooths the jagged histograms short reads would otherwise produce.
    Replicate ``uk.ac.babraham.FastQC.Modules.GCCalculations.GCModel`` (0.12.1).

    Parameters
    ----------
    read_length : int
        Read length ``L`` (> 0).

    Returns
    -------
    model : list of list of tuple of (int, float)
        ``model[g]`` is a list of ``(percent_bin, weight)`` pairs, for each ``g``
        in ``0..read_length``. ``percent_bin`` is 0-100; the weights for each ``g`` sum to 1.
    """
    raise NotImplementedError


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Per sequence GC content.

    Each read in ``read_hist`` adds ``count * weight`` to the bins from
    ``gc_model(length)[gc_count]``. Length-0 reads are skipped.
    (FastQC trims reads >1000bp to a multiple of 1000 first. That is not replicated,
    because ``read_hist`` has whole-read GC; the goldens' tolerance absorbs it.)

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, ``columns=COLUMNS``. 101 rows: ``GC Content`` 0..100 (int),
        ``Count`` float.

        ``status``: fit a normal distribution to the histogram. Its mean is the mode bin,
        refined by FastQC's averaging around the mode; its sd comes from the histogram.
        Scale it to the total count. ``deviation_percent`` = ``sum |observed - theoretical|
        / total * 100``. ``"fail"`` if it is > ``gc_sequence.error``; ``"warn"`` if >
        ``gc_sequence.warn``.
    """
    raise NotImplementedError
