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

from fastqc_pb.config import Config
from fastqc_pb.reader import Encoding, detect_encoding

NUM_TILES_TO_READ_BEFORE_SAMPLING = 10000
# After the first NUM_TILES_TO_READ_BEFORE_SAMPLING reads, FastQC samples every 10th read
TILE_SAMPLING_INTERVAL = 10
# FastQC's duplication module keeps only the first 50bp of reads longer than that
DUP_SEQ_LENGTH = 50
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
    "tile": pl.Int64,  # FastQC parses tiles as integers ("011" -> 11)
    "position": pl.UInt32,
    "sum_qchar": pl.UInt64,  # sum of ASCII quality codes
    "count": pl.UInt64,
}
ADAPTER_POS_SCHEMA = {
    "adapter": pl.String,  # the adapter's ``name``
    "first_pos": pl.UInt32,  # 1-based start of this adapter's FIRST occurrence in the read
    # (each adapter is searched for independently; see Tables.adapter_pos)
    "count": pl.UInt64,
}
DUP_COUNTS_SCHEMA = {"seq": pl.String, "count": pl.UInt64, "first_idx": pl.UInt64}


@dataclass(frozen=True)
class ChunkStart:
    """Where a chunk starts in its file: how many reads come before it.

    The two counts differ when earlier chunks hold reads with an empty quality string.
    Both are 0 for a whole file or its first chunk.

    Attributes
    ----------
    start_index : int, default 0
        Number of reads **with a non-empty quality string** before this chunk. Used only
        for tile sampling, so the tiles of separately computed chunks merge exactly.
    read_offset : int, default 0
        Number of reads (**all** reads, empty ones included) before this chunk. Used only
        for ``dup_counts.first_idx`` and ``read_count_at_dup_limit``, so they are global
        read indices.
    """

    start_index: int = 0
    read_offset: int = 0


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
        ``(position, qchar) -> count`` over all reads. Feeds Per base sequence quality and encoding.
    pos_base : polars.DataFrame
        ``(position, base) -> count`` with ``base`` in ``A C G T N`` (uppercase;
        lowercase input is uppercased; other characters are not counted).
        Feeds Per base sequence content, Per base N content and %GC.
    tile_pos_qual : polars.DataFrame
        ``(tile, position) -> sum_qchar, count``: for each tile and 1-based base position within
        the read (as in ``pos_qual``), the sum of quality codes and how many there were.
        ``position`` is **not** ``tile_split_position`` (the header field that holds the
        tile). Follows FastQC 0.12.1's ``PerTileQualityScores.processSequence`` (checked
        with ``javap``):

        * Reads with an empty quality string are skipped entirely (not even counted).
        * Sampling: each remaining read gets a **global** 1-based index
          (``chunk_start.start_index`` + its index among this chunk's non-empty reads; see
          :class:`ChunkStart`). Reads with index <= 10,000 are used; after that only indices
          divisible by 10.
        * The tile comes from the read's header, ``name`` + ``" "`` + ``description``
          (see :func:`get_tile_header`), via :func:`get_tile_split_position` (decided once, by the
          first sampled read) and :func:`parse_tile`.
        * If the first sampled read has no tile, or any later sampled read's tile can't be
          parsed, tiles are **disabled**: ``tiles_disabled`` is true and this table is empty.
    tile_split_position : int or None
        The ``:``-field index the tiles come from (4 or 2), fixed by the first sampled read;
        ``None`` while no read has been sampled (or when tiles are disabled by it). Only
        used to parse tiles from headers; unrelated to the ``position`` column of
        ``tile_pos_qual``.
    tiles_disabled : bool
        True when FastQC would drop Per tile sequence quality (see ``tile_pos_qual``).
    adapter_pos : polars.DataFrame
        ``(adapter, first_pos) -> count``: how many reads have their first occurrence of
        ``adapter`` (its ``name``) starting at 1-based position ``first_pos``. Reads without
        any adapter add no rows. Adapter Content turns this into cumulative %. Follows FastQC
        0.12.1's ``AdapterContent`` (checked by running ``fastqc`` on toy reads):

        * Each adapter is searched for **independently**, like Java's
          ``read.indexOf(adapter)``. A read that contains several adapters counts once
          for **each** of them, even when they overlap: with adapters
          ``A = AAAACCCC`` and ``C = CCCCGGGG``, the read ``AAAACCCCGGGG...`` adds
          ``(A, 1)`` and ``(C, 5)``. A combined search such as ``str.find_many``, which
          returns non-overlapping matches, gets this wrong.
        * Only the **first** (leftmost) occurrence of an adapter in a read counts; later
          repeats of the same adapter in that read are ignored.
        * Matching is exact (no mismatches; ``N`` is not a wildcard) on the **uppercased**
          read, so lowercase bases match. Adapter sequences are already uppercase.
        * **Read order doesn't matter**: each read's contribution depends only on that read,
          so splitting the file into chunks and summing their counts gives exactly the same
          table. A read shorter than an adapter simply cannot contain it.
        * The read's length is not stored, and Adapter Content doesn't need it: a read
          with ``first_pos = p`` counts at every position from ``p`` to the end of the
          plot, even if the read is shorter than the plot. For example, a 10 bp read with
          ``A`` at 1 in a file of 20 bp reads still counts for ``A`` at positions 11-13.
          This is because the plot shows, at each position, the % of **all** reads with the
          adapter starting **at or before** that position. A short read meets that condition
          at positions it never reaches, and every read (with or without an adapter) stays
          in the denominator at every position.
    dup_counts : polars.DataFrame
        ``seq -> count, first_idx`` for duplication/overrepresented. ``seq`` is the read
        truncated to its first 50bp if the read is longer than 50bp, else the whole read
            (FastQC 0.12.1 ``OverRepresentedSeqs``, checked with ``javap``; older FastQC
            versions used "longer than 75bp").
        Only the first ``cfg.dup_unique_limit`` distinct ``seq`` values (in file order) are
        tracked; occurrences of tracked values keep being counted after the limit.
        ``first_idx`` is the 0-based global index (``chunk_start.read_offset`` + 0-based
        index within the chunk) of the first read with that ``seq``; rows are sorted by it.
    read_count_at_dup_limit : int
        Global 1-based index (``chunk_start.read_offset`` + 1-based index within this chunk) of the
        read that added the ``cfg.dup_unique_limit``-th distinct ``seq``; if the limit was
        never reached, the global index of this chunk's last read (``read_offset +
        total_reads``). FastQC calls this ``countAtUniqueLimit``: its ``count`` covers
        every read (empty ones too), and it stops updating once the limit is reached
        (checked with ``javap``).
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
    tile_split_position: int | None
    tiles_disabled: bool
    read_count_at_dup_limit: int
    total_reads: int
    min_qchar: int | None
    filename: str

    @property
    def encoding(self) -> Encoding:
        """The file's quality encoding.

        Returns
        -------
        encoding : Encoding
            ``detect_encoding(min_qchar)``, or ``Encoding("Illumina 1.5", 64)`` when
            ``min_qchar`` is ``None`` (no qualities: an empty file, or only zero-length
            reads). That fallback is chosen to match FastQC 0.12.1, which reports
            Illumina 1.5 for such files (checked by running ``fastqc`` on them). No
            module uses the offset when there are no qualities, so only the Basic
            Statistics Encoding text depends on it.
        """
        if self.min_qchar is not None:
            return detect_encoding(self.min_qchar)
        return Encoding("Illumina 1.5", 64)

    @property
    def max_length(self) -> int:
        """The longest read.

        Returns
        -------
        max_length : int
            Longest read length in ``read_hist`` (0 if there are no reads).
        """
        return self.read_hist.select(pl.col("length")).max().item() or 0


def get_tile_header() -> pl.Expr:
    """Build the header text FastQC searches for a tile (its ``Sequence.getID()``).

    Vectorized over the ``name`` and ``description`` columns of a frame from
    ``reader.scan_reads``.

    Returns
    -------
    header : polars.Expr
        String expression: ``name`` when ``description`` is null or empty, else
        ``name + " " + description``. E.g. SRA-style ``ERR5069949.2151832`` +
        ``NS500628:121:HK3MMAFX2:2:21208:10793:15304/1``.
    """
    name = pl.col("name")
    description = pl.col("description")
    return (
        pl.when(description.is_null() | (description == ""))
        .then(name)
        .otherwise(pl.concat_str(name, pl.lit(" "), description))
    )


def get_tile_split_position(header: str) -> int | None:
    """Which ``:``-separated field holds the tile, decided from one header.

    Parameters
    ----------
    header : str
        From :func:`get_tile_header`.

    Returns
    -------
    split_position : int or None
        Index into ``header.split(":")`` of the tile field (FastQC's ``splitPosition``; not
        a base position in the read), chosen by how many fields the split gives:

        * 7 or more fields (Casava 1.8+, e.g. ``inst:run:flowcell:lane:tile:x:y``):
          returns ``4``.
        * 5 or 6 fields (older, e.g. ``inst:lane:tile:x:y``): returns ``2``.
        * Fewer than 5 fields (e.g. ``"a:b:c:d"``, ``"read1"``): returns ``None``
          (no tiles).
    """
    tile_fields = header.split(":")
    if len(tile_fields) >= 7:
        return 4
    if len(tile_fields) >= 5:
        return 2
    return None


def parse_tile(header: pl.Expr, split_position: int | None) -> pl.Expr:
    """Parse the tile number from each header, like FastQC's ``Integer.parseInt``.

    Parameters
    ----------
    header : polars.Expr
        String expression, from :func:`get_tile_header`.
    split_position : int, optional
        From :func:`get_tile_split_position`; ``None`` gives an all-null result.

    Returns
    -------
    tile : polars.Expr
        ``Int32`` expression: field ``split_position`` of ``header.split(":")`` as an integer,
        or null when there are not more than ``split_position`` fields or the field is not a
        Java ``int`` (optional sign, ASCII digits only, within the 32-bit range;
        ``"011"`` -> 11, ``"+11"`` -> 11, ``" 11"`` -> null, ``"2147483648"`` -> null).
        Using ``Int32`` so it will overflow when FASTQC would.
    """
    if split_position is None:
        return pl.lit(None, dtype=pl.Int32)
    return (
        header.str.split(":")
        .list.get(split_position, null_on_oob=True)
        .cast(pl.Int32, strict=False)
    )


def compute_tables(
    scanned_read_lf: pl.LazyFrame,
    cfg: Config,
    adapters: pl.DataFrame,
    filename: str,
    chunk_start: ChunkStart | None = None,
) -> Tables:
    """Build all :class:`Tables` in one pass.

    Use vectorized polars (explode / str ops / group_by) rather than Python loops
    over reads, except where FastQC's order-dependent rules make that impossible
    (the dup-limit cut-off and tile sampling need a row index).

    Parameters
    ----------
    scanned_read_lf : polars.LazyFrame
        Reads from ``reader.scan_reads``.
    cfg : Config
        Run options; ``cfg.dup_unique_limit`` caps ``dup_counts``.
    adapters : polars.DataFrame
        Adapters to search for, with schema
        :data:`~fastqc_pb.adapters.NAMED_SEQUENCES_SCHEMA` (``adapter_pos`` uses their
        ``name``).
    filename : str
        Stored in ``Tables.filename`` (file name without directory).
    chunk_start : ChunkStart, optional
        How many reads come before this chunk in the file. ``None`` means ``ChunkStart()``
        (a whole file or its first chunk).

    Returns
    -------
    tables : Tables
        The aggregates for these reads.
    """
    chunk_start = chunk_start or ChunkStart()
    start_index, read_offset = chunk_start.start_index, chunk_start.read_offset

    # Defining some operations I'll have to do in each table
    seq = pl.col("sequence").str.to_uppercase()
    codes = (
        pl.col("quality_scores")
        .str.split("")
        # Polars doesn't have ord, which is why we're casting to binary and back to int
        .list.eval(pl.element().cast(pl.Binary).bin.reinterpret(dtype=pl.UInt8).cast(pl.UInt32))
    )

    def positions(col: str) -> pl.Expr:
        """1-based position list per read, one entry per byte of ``col``."""
        return pl.int_ranges(1, pl.col(col).str.len_bytes() + 1, dtype=pl.UInt32)

    read_hist_query = (
        scanned_read_lf.select(
            seq.str.len_chars().alias("length"),
            seq.str.count_matches("[GC]").alias("gc_count"),
            seq.str.count_matches("[N]").alias("n_count"),
            # clip - any zero becomes 1, so there is no divide by 0
            # fill_null - replace nulls with 0
            mean_qchar=(codes.list.sum() // codes.list.len().clip(1)).fill_null(0).cast(pl.UInt32),
        )
        .group_by("length", "gc_count", "n_count", "mean_qchar")
        .agg(count=pl.len().cast(pl.UInt64))
    )

    pos_qual_query = (
        scanned_read_lf.select(codes.alias("qchar"), position=positions("quality_scores"))
        .explode("qchar", "position")
        .drop_nulls("qchar")
        .group_by("position", "qchar")
        .agg(count=pl.len().cast(pl.UInt64))
    )

    pos_base_query = (
        scanned_read_lf.select(
            seq.str.split("").alias("base"),
            position=positions("sequence"),
        )
        .explode("base", "position")
        .filter(pl.col("base").is_in(list("ACGTN")))
        .group_by("position", "base")
        .agg(count=pl.len().cast(pl.UInt64))
    )

    #  Sampling the reads, because that's how tiles are specced.
    # FastQC 0.12.1 counts non-empty reads (1-based) and samples count <= 10000 or
    # count % 10 == 0; with the 0-based file-wide index: idx < 10000 or idx % 10 == 9.
    nonempty_lf = scanned_read_lf.filter(pl.col("quality_scores").str.len_bytes() > 0)
    # read_idx is added by with_row_index below; cast so adding start_index can't overflow
    global_idx = pl.col("read_idx").cast(pl.UInt64) + start_index
    sampled_reads_lf = (
        nonempty_lf.with_row_index("read_idx")
        .filter(
            (global_idx < NUM_TILES_TO_READ_BEFORE_SAMPLING)
            | (global_idx % TILE_SAMPLING_INTERVAL == TILE_SAMPLING_INTERVAL - 1)
        )
        .drop("read_idx")
    )

    # FastQC takes the split position from the first sampled read;
    # first makes collect stop after 1 row, so the cost is trivial
    first_header = sampled_reads_lf.select(get_tile_header().first()).collect().item()
    # None when no read has a quality string (.first() of zero rows gives one null row)
    split_position = (
        get_tile_split_position(first_header) if first_header is not None else None
    )  # scalar Python, called once

    tile_pos_qual_query = (
        sampled_reads_lf.select(
            parse_tile(get_tile_header(), split_position).alias("tile").cast(pl.Int64),
            codes.alias("qchar"),
            position=positions("quality_scores"),
        )
        .explode("qchar", "position")
        .group_by("tile", "position")
        .agg(
            pl.col("qchar").cast(pl.UInt64).sum().alias("sum_qchar"), count=pl.len().cast(pl.UInt64)
        )
    )

    # One column per adapter (named after it): the 1-based start of its first occurrence,
    # null if absent. Each adapter is searched for independently, like FastQC's indexOf;
    # str.find_many would miss overlapping adapters and give only one match per read.
    adapter_pos_query = (
        scanned_read_lf.select(
            (seq.str.find(ad_seq, literal=True) + 1).cast(pl.UInt32).alias(name)
            for name, ad_seq in adapters.select("name", "seq").iter_rows()
        )
        .unpivot(variable_name="adapter", value_name="first_pos")
        .drop_nulls("first_pos")
        .group_by("adapter", "first_pos")
        .agg(count=pl.len())
        # also fixes first_pos's Null dtype when there are no adapters
        .cast(pl.Schema(ADAPTER_POS_SCHEMA))
    )

    dup_query = (
        scanned_read_lf.with_row_index("idx")
        .group_by(seq.str.slice(0, DUP_SEQ_LENGTH).alias("seq"))
        .agg(
            count=pl.len().cast(pl.UInt64),
            first_idx=pl.col("idx").cast(pl.UInt64).min() + read_offset,
        )
        .sort("first_idx")
        .head(cfg.dup_unique_limit)
    )

    read_hist_df, pos_qual_df, pos_base_df, tile_pos_qual_df, adapter_pos_df, dup_df = (
        pl.collect_all(
            [
                read_hist_query,
                pos_qual_query,
                pos_base_query,
                tile_pos_qual_query,
                adapter_pos_query,
                dup_query,
            ]
        )
    )
    # This needs to run after the collection
    tiles_disabled = tile_pos_qual_df.select(pl.col("tile").is_null().any()).item()
    if tiles_disabled:
        tile_pos_qual_df = pl.DataFrame(schema=TILE_POS_QUAL_SCHEMA)

    total_reads = read_hist_df.select(pl.col("count")).sum().item()
    read_count_at_dup_limit = (
        dup_df["first_idx"][-1] + 1
        if dup_df.height == cfg.dup_unique_limit
        else read_offset + total_reads
    )

    return Tables(
        read_hist=read_hist_df,
        pos_qual=pos_qual_df,
        pos_base=pos_base_df,
        tile_pos_qual=tile_pos_qual_df,
        adapter_pos=adapter_pos_df,
        dup_counts=dup_df,
        tile_split_position=split_position,
        tiles_disabled=tiles_disabled,
        read_count_at_dup_limit=read_count_at_dup_limit,
        total_reads=total_reads,
        min_qchar=pos_qual_df.select(pl.col("qchar")).min().item(),
        filename=filename,
    )


def merge_tables(a: Tables, b: Tables, cfg: Config) -> Tables:
    """Combine the tables of two chunks as if they had been computed on ``a`` then ``b``.

    Count tables are summed per key, ``total_reads`` adds, ``min_qchar`` is the min,
    ``filename`` comes from ``a``.

    ``tile_pos_qual`` is summed like the other count tables. This is exact provided ``b``
    was computed with ``chunk_start.start_index`` = ``a``'s start index + ``a``'s number of
    non-empty reads (``a.total_reads`` minus its length-0 reads). Tile state:
    ``tile_split_position`` is ``a``'s if set, else ``b``'s; the result is disabled (empty
    tile table) if either input is, or if both have a split position and they differ.

    ``dup_counts`` and ``read_count_at_dup_limit`` depend on read order. They assume ``b`` was
    computed with ``chunk_start.read_offset`` = ``a``'s read offset + ``a.total_reads``, so that
    ``first_idx`` is a global index in both. ``dup_counts`` is grouped by ``seq`` (``count``
    summed, ``first_idx`` the min), sorted by ``first_idx`` and cut to the first
    ``cfg.dup_unique_limit`` rows. This keeps every key ``a`` tracked, then adds ``b``'s new
    keys in file order. ``read_count_at_dup_limit`` is ``first_idx + 1`` of the last merged
    row if the merged table has ``cfg.dup_unique_limit`` rows, else ``b``'s (which is then
    ``b``'s read offset + ``b.total_reads``).

    The tracked keys, their order and ``read_count_at_dup_limit`` are exact: ``b`` tracks
    its first ``cfg.dup_unique_limit`` distinct keys, which always include the new keys the
    merged table needs. The counts are exact only while the combined number of distinct
    ``seq`` values is at most ``cfg.dup_unique_limit``. Beyond that, a key tracked by ``a``
    but first seen in ``b`` after ``b`` reached its own limit is missing from
    ``b.dup_counts``, so its occurrences in ``b`` are not counted.

    Parameters
    ----------
    a : Tables
        Tables of the earlier chunk.
    b : Tables
        Tables of the later chunk.
    cfg : Config
        The config both chunks were computed with. Only ``cfg.dup_unique_limit`` is used:
        it caps the merged ``dup_counts`` and tells whether the merge reached the limit.

    Returns
    -------
    merged : Tables
        New tables; ``a`` and ``b`` are not modified.
    """

    def _merge_two_dataframes(
        a_df: pl.DataFrame,
        b_df: pl.DataFrame,
        non_grouping_columns: list[str] | None = None,
    ) -> pl.DataFrame:
        """Stack two count tables and sum the value columns per key.

        The key columns are all columns not in ``non_grouping_columns``. Key and value
        columns keep ``a_df``'s column order, and the result is sorted by the keys.

        Parameters
        ----------
        a_df : polars.DataFrame
            First table.
        b_df : polars.DataFrame
            Second table, with the same columns, in the same order and with the same dtypes
            as ``a_df``.
        non_grouping_columns : list of str, optional
            The value columns to sum; ``None`` means ``["count"]``.

        Returns
        -------
        merged_df : polars.DataFrame
            One row per distinct key, with the value columns summed.

        Raises
        ------
        polars.exceptions.ShapeError
            If the two tables have different column names or numbers of columns.
        polars.exceptions.SchemaError
            If their column dtypes differ.
        """
        if non_grouping_columns is None:
            non_grouping_columns = ["count"]
        columns_to_group_by = [c for c in a_df.columns if c not in non_grouping_columns]
        columns_to_sum = [c for c in a_df.columns if c in non_grouping_columns]
        merged_df = (
            a_df.vstack(b_df)
            .group_by(columns_to_group_by)
            .agg(pl.col(columns_to_sum).sum())
            .sort(columns_to_group_by)
        )
        return merged_df

    read_hist, pos_qual, pos_base, adapter_pos = (
        _merge_two_dataframes(getattr(a, name), getattr(b, name))
        for name in ("read_hist", "pos_qual", "pos_base", "adapter_pos")
    )

    tiles_disabled = (
        a.tiles_disabled
        or b.tiles_disabled
        or (
            a.tile_split_position is not None
            and b.tile_split_position is not None
            and a.tile_split_position != b.tile_split_position
        )
    )
    tile_pos_qual = (
        pl.DataFrame(schema=TILE_POS_QUAL_SCHEMA)
        if tiles_disabled
        else _merge_two_dataframes(a.tile_pos_qual, b.tile_pos_qual, ["sum_qchar", "count"])
    )
    tile_split_position = (
        a.tile_split_position if a.tile_split_position is not None else b.tile_split_position
    )

    dup_counts = (
        pl.concat([a.dup_counts, b.dup_counts])
        .group_by("seq")
        .agg(pl.col("count").sum(), pl.col("first_idx").min())
        .sort("first_idx")
        .head(cfg.dup_unique_limit)
    )

    if dup_counts.height == cfg.dup_unique_limit:
        read_count_at_dup_limit = dup_counts["first_idx"][-1] + 1
    else:
        read_count_at_dup_limit = b.read_count_at_dup_limit

    if a.min_qchar is None:
        min_qchar = b.min_qchar
    elif b.min_qchar is None:
        min_qchar = a.min_qchar
    else:
        min_qchar = min(a.min_qchar, b.min_qchar)

    return Tables(
        read_hist=read_hist,
        pos_qual=pos_qual,
        pos_base=pos_base,
        tile_pos_qual=tile_pos_qual,
        adapter_pos=adapter_pos,
        dup_counts=dup_counts,
        tile_split_position=tile_split_position,
        tiles_disabled=tiles_disabled,
        read_count_at_dup_limit=read_count_at_dup_limit,
        total_reads=a.total_reads + b.total_reads,
        min_qchar=min_qchar,
        filename=a.filename,
    )
