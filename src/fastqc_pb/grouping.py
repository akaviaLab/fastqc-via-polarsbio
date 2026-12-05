"""FastQC's base-position grouping (``uk.ac.babraham.FastQC.Graphs.BaseGroup``)."""

from __future__ import annotations

import numpy as np

SINGLE_BIN_READ_SIZE = 75
TOO_BIG_READ = 10**20


def linear_interval(max_len: int) -> int:
    """FastQC's ``getLinearInterval``: the bin width used for reads longer than 75bp.

    Try widths 2, 5, 10, 20, 50, 100, 200, 500, ... (``{2, 5, 10} * 10**k``) in order and
    pick the first one for which::

        group_count = 9 + ceil((max_len - 9) / interval)

    is ``< 75``. (Positions 1-9 always get their own bins.) ``group_count`` is only used
    for the test; it is not returned.

    Examples: 76 -> 2, 150 -> 5, 250 -> 5, 1000 -> 20.

    Parameters
    ----------
    max_len : int
        Longest read length. Only meaningful for ``max_len > 75``.

    Returns
    -------
    bin_width : int
        The bin width (number of positions per bin after position 9).

    Raises
    ------
    ValueError - if the reads are larger than TOO_BIG_SIZE (defined above, as 10**20)
    """
    if max_len <= SINGLE_BIN_READ_SIZE:
        return 1
    candidate_intervals = np.array([2, 5, 10])
    while candidate_intervals.max() < (10**10):
        group_counts = np.ceil(9 + ((max_len - 9) / candidate_intervals))
        smaller_than = np.argwhere(group_counts < SINGLE_BIN_READ_SIZE)
        if len(smaller_than):
            return candidate_intervals[smaller_than.min()]
        candidate_intervals *= 10
    msg = f"Reads seem too big, and have gone over {TOO_BIG_READ} bp."
    raise (ValueError(msg))


def base_groups(max_len: int, nogroup: bool = False) -> list[tuple[int, int]]:
    """FastQC's position bins.

    The bins cover ``1..max_len`` with no gaps and no overlap.

    * ``max_len == 0``: empty list.
    * ``nogroup=True`` or ``max_len <= 75``: one bin per position.
    * Otherwise, FastQC's default linear grouping (``makeLinearBaseGroups``) with
      ``interval = linear_interval(max_len)``::

          start = 1
          while start <= max_len:
              end = start + interval - 1
              if start < 10: end = start
              if start == 10 and interval > 10: end = interval - 1
              end = min(end, max_len)
              emit (start, end)
              if start < 10: start += 1
              elif start == 10 and interval > 10: start = interval
              else: start += interval

      E.g. 150bp -> 1..9, (10,14), (15,19), ..., (145,149), (150,150).
      1000bp (interval 20) -> 1..9, (10,19), (20,39), (40,59), ..., (980,999), (1000,1000).

    Parameters
    ----------
    max_len : int
        Longest read length.
    nogroup : bool, default False
        FastQC ``--nogroup``: never group.

    Returns
    -------
    groups : list of tuple of (int, int)
        The bins as 1-based inclusive ``(start, end)`` pairs, in position order.
    """
    groups = []
    if max_len == 0:
        return groups
    interval = 1 if nogroup else linear_interval(max_len=max_len)
    start = 1
    while start <= max_len:
        _interval = 1 if start < 10 else interval
        if start == 10 and _interval > 10:  # Kind of stupid FASTQC specific behavior
            end = _interval - 1
            groups.append((start, end))
            start = _interval
        else:  # Honestly, I'd keep just this branch if I didn't want to conform to FASTQC
            end = min(start + _interval - 1, max_len)
            groups.append((start, end))
            start += _interval
    return groups


def group_label(start: int, end: int) -> str:
    """Format a bin the way FastQC writes it in the ``Base`` / ``Position`` column.

    Parameters
    ----------
    start : int
        First position of the bin (1-based).
    end : int
        Last position of the bin (inclusive).

    Returns
    -------
    label : str
        ``"7"`` when ``start == end``, else ``"10-14"``.
    """
    if start == end:
        return str(start)
    return f"{start}-{end}"
