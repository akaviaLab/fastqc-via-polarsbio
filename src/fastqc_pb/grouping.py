"""FastQC's base-position grouping (``uk.ac.babraham.FastQC.Graphs.BaseGroup``)."""

from __future__ import annotations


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
    interval : int
        The bin width (number of positions per bin after position 9).
    """
    raise NotImplementedError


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
    raise NotImplementedError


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
    raise NotImplementedError
