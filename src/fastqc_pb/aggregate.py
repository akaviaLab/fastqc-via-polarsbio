"""Mergeable count tables: one pass over the reads feeds every QC module.

Quality values are stored as **raw ASCII codes** (e.g. ``'I'`` -> 73), never as Phred
scores. The encoding (offset 33 or 64) is a property of the whole file, so it is
resolved only when modules run (:attr:`Tables.encoding`). This keeps
:func:`merge_tables` exact.

Positions are **1-based** everywhere.
"""

from __future__ import annotations

from dataclasses import dataclass

import polars as pl

from fastqc_pb.adapters import Adapter
from fastqc_pb.config import Config
from fastqc_pb.reader import Encoding

# Schemas of the tables (names -> dtypes). Tests check these exactly.
READ_HIST_SCHEMA = {
    "length": pl.UInt32,  # read length
    "gc_count": pl.UInt32,  # number of G + C in the read
    "n_count": pl.UInt32,  # number of N in the read
    "mean_qchar": pl.UInt32,  # floor(mean ASCII quality code); 0 for length-0 reads
    "count": pl.UInt64,
}
POS_QUAL_SCHEMA = {"position": pl.UInt32, "qchar": pl.UInt32, "count": pl.UInt64}
POS_BASE_SCHEMA = {"position": pl.UInt32, "base": pl.String, "count": pl.UInt64}
TILE_POS_QUAL_SCHEMA = {
    "tile": pl.String,
    "position": pl.UInt32,
    "sum_qchar": pl.UInt64,  # sum of ASCII quality codes
    "n": pl.UInt64,
}
ADAPTER_POS_SCHEMA = {
    "adapter": pl.String,  # Adapter.name
    "first_pos": pl.UInt32,  # 1-based position of the adapter's FIRST occurrence in the read
    "count": pl.UInt64,
}
DUP_COUNTS_SCHEMA = {"seq": pl.String, "count": pl.UInt64}


@dataclass
class Tables:
    """All per-file aggregates.

    Attributes
    ----------
    read_hist : polars.DataFrame
        Per-read histogram, see :data:`READ_HIST_SCHEMA`. One row per distinct
        ``(length, gc_count, n_count, mean_qchar)``. Feeds Basic Statistics,
        Per sequence quality, Per sequence GC content and Sequence Length Distribution.
    pos_qual : polars.DataFrame
        ``(position, qchar) -> count``. Feeds Per base sequence quality and encoding.
    pos_base : polars.DataFrame
        ``(position, base) -> count`` with ``base`` in ``A C G T N`` (uppercase;
        lowercase input is uppercased; other characters are not counted).
        Feeds Per base sequence content, Per base N content and %GC.
    tile_pos_qual : polars.DataFrame
        ``(tile, position) -> sum_qchar, n``. Empty when the read names carry
        no Illumina tile. Sampling follows FastQC and uses each read's **global** 1-based
        index in the file (``start_index`` + its 1-based index within the chunk): every read
        with global index <= 10,000 is counted, and after that only reads whose global
        index is divisible by 10.
    adapter_pos : polars.DataFrame
        ``(adapter, first_pos) -> count``. A read is counted once per adapter,
        at the first (leftmost) exact occurrence. Modules turn this into cumulative %.
    dup_counts : polars.DataFrame
        ``seq -> count`` for duplication/overrepresented. ``seq`` is the read
        truncated to 50bp if the read is longer than 75bp, else the whole read.
        Only the first ``cfg.dup_unique_limit`` distinct ``seq`` values (in file order) are
        tracked; occurrences of tracked values keep being counted after the limit.
    dup_count_at_limit : int
        Number of reads processed when the limit was reached
        (``total_reads`` if it never was). FastQC calls this ``countAtUniqueLimit``.
    total_reads : int
        Number of reads.
    min_qchar : int or None
        Lowest ASCII quality code in the file (``None`` if no qualities).
    filename : str
        File name (no directory) as shown in Basic Statistics.
    """

    read_hist: pl.DataFrame
    pos_qual: pl.DataFrame
    pos_base: pl.DataFrame
    tile_pos_qual: pl.DataFrame
    adapter_pos: pl.DataFrame
    dup_counts: pl.DataFrame
    dup_count_at_limit: int
    total_reads: int
    min_qchar: int | None
    filename: str

    @property
    def encoding(self) -> Encoding:
        """The file's quality encoding.

        Returns
        -------
        encoding : Encoding
            ``detect_encoding(min_qchar)``, or Sanger (offset 33) when ``min_qchar``
            is ``None`` (no qualities).
        """
        raise NotImplementedError

    @property
    def max_length(self) -> int:
        """The longest read.

        Returns
        -------
        max_length : int
            Longest read length in ``read_hist`` (0 if there are no reads).
        """
        raise NotImplementedError


def extract_tile(name: str) -> str | None:
    """Get the tile from an Illumina read name, as FastQC does.

    Split the name (up to the first whitespace) on ``:``:

    * 7 or more fields (Casava 1.8+: ``inst:run:flowcell:lane:tile:x:y``) -> field 4 (0-based)
    * 5 or 6 fields (older: ``inst:lane:tile:x:y``) -> field 2
    * otherwise -> ``None``

    Parameters
    ----------
    name : str
        Read name as in the ``name`` column (no leading ``@``).

    Returns
    -------
    tile : str or None
        The tile field as a string, or ``None`` if the name has no tile.
    """
    raise NotImplementedError


def compute_tables(
    lf: pl.LazyFrame,
    cfg: Config,
    adapters: list[Adapter],
    filename: str,
    start_index: int = 0,
) -> Tables:
    """Build all :class:`Tables` in one pass.

    Use vectorized polars (explode / str ops / group_by) rather than Python loops
    over reads, except where FastQC's order-dependent rules make that impossible
    (the dup-limit cut-off and tile sampling need a row index).

    Parameters
    ----------
    lf : polars.LazyFrame
        Reads from ``reader.scan_reads``.
    cfg : Config
        Run options; ``cfg.dup_unique_limit`` caps ``dup_counts``.
    adapters : list of Adapter
        Adapters to search for (``adapter_pos`` uses their ``name``).
    filename : str
        Stored in ``Tables.filename`` (file name without directory).
    start_index : int, default 0
        Number of reads in the file before this chunk (0 for a whole file
        or the first chunk). Used only for tile sampling, so the tiles of separately
        computed chunks merge exactly.

    Returns
    -------
    tables : Tables
        The aggregates for these reads.
    """
    raise NotImplementedError


def merge_tables(a: Tables, b: Tables, dup_unique_limit: int = 100_000) -> Tables:
    """Combine the tables of two chunks as if they had been computed on ``a`` then ``b``.

    Count tables are summed per key, ``total_reads`` adds, ``min_qchar`` is the min,
    ``filename`` comes from ``a``.

    ``tile_pos_qual`` is summed like the other count tables. This is exact provided ``b``
    was computed with ``start_index = a.total_reads`` (plus ``a``'s own start index).

    ``dup_counts`` and ``dup_count_at_limit`` depend on read order. The merge is exact only
    while the combined number of distinct ``seq`` values is at most ``dup_unique_limit``.
    Beyond that, it approximates: keys of ``b`` not already in ``a`` are added until the
    limit is reached.

    Parameters
    ----------
    a : Tables
        Tables of the earlier chunk.
    b : Tables
        Tables of the later chunk.
    dup_unique_limit : int, default 100_000
        Same value as ``cfg.dup_unique_limit`` used for both chunks.

    Returns
    -------
    merged : Tables
        New tables; ``a`` and ``b`` are not modified.
    """
    raise NotImplementedError
