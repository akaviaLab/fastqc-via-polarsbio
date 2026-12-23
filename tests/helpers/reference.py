"""Pure-Python reference implementation of ``aggregate.compute_tables``.

Slow but obviously correct, so that:

* module tests can build ``Tables`` without depending on ``compute_tables``;
* ``test_aggregate.py`` can compare ``compute_tables`` against it.

It follows the rules documented in ``fastqc_pb.aggregate`` exactly.
"""

from __future__ import annotations

import copy
import re
from collections import Counter, defaultdict
from collections.abc import Sequence
from pathlib import Path

import polars as pl

from fastqc_pb.adapters import NAMED_SEQUENCES_SCHEMA
from fastqc_pb.aggregate import (
    ADAPTER_POS_SCHEMA,
    DUP_COUNTS_SCHEMA,
    POS_BASE_SCHEMA,
    POS_QUAL_SCHEMA,
    READ_HIST_SCHEMA,
    TILE_POS_QUAL_SCHEMA,
    ChunkStart,
    Tables,
)
from fastqc_pb.config import Config
from fastqc_pb.limits import DEFAULT_LIMITS, Limits
from helpers.fastq import Read

DATA_DIR = Path(__file__).resolve().parents[2] / "src" / "fastqc_pb" / "data"

#: Sort keys used to put tables in a canonical row order.
SORT_KEYS = {
    "read_hist": ["length", "gc_count", "n_count", "mean_qchar"],
    "pos_qual": ["position", "qchar"],
    "pos_base": ["position", "base"],
    "tile_pos_qual": ["tile", "position"],
    "adapter_pos": ["adapter", "first_pos"],
    "dup_counts": ["first_idx"],
}


def named_sequences(*pairs: tuple[str, str]) -> pl.DataFrame:
    """Build a named-sequence table (adapters or contaminants) from ``(name, seq)`` pairs.

    Parameters
    ----------
    *pairs : tuple of (str, str)
        ``(name, seq)`` entries, in list order.

    Returns
    -------
    sequences : polars.DataFrame
        Columns ``name`` and ``seq`` (``NAMED_SEQUENCES_SCHEMA``).
    """
    return pl.DataFrame(list(pairs), schema=NAMED_SEQUENCES_SCHEMA, orient="row")


def parse_named(path: Path) -> pl.DataFrame:
    """Minimal parser for the bundled adapter/contaminant files (independent of the package).

    Parameters
    ----------
    path : Path
        A ``name<TAB(s)>seq`` file.

    Returns
    -------
    adapters : polars.DataFrame
        Entries in file order (columns ``name`` and ``seq``).
    """
    out = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = [f for f in line.split("\t") if f.strip()]
        out.append((fields[0].strip(), fields[-1].strip().upper()))
    return named_sequences(*out)


DEFAULT_ADAPTERS: pl.DataFrame = parse_named(DATA_DIR / "adapters.tsv")


def default_limits() -> Limits:
    """A fresh deep copy of ``DEFAULT_LIMITS``.

    Returns
    -------
    limits : Limits
        Safe to mutate.
    """
    return copy.deepcopy(DEFAULT_LIMITS)


def tile_header_ref(r: Read) -> str:
    """Reference ``aggregate.get_tile_header``: name, plus " " + description if any."""
    return f"{r.name} {r.desc}" if r.desc else r.name


def tile_split_position_ref(header: str) -> int | None:
    """Reference ``aggregate.get_tile_split_position``."""
    n = len(header.split(":"))
    return 4 if n >= 7 else 2 if n >= 5 else None


def parse_tile_ref(header: str, split_position: int) -> int | None:
    """Reference ``aggregate.parse_tile`` (Java ``Integer.parseInt`` semantics)."""
    fields = header.split(":")
    if len(fields) <= split_position:
        return None
    f = fields[split_position]
    if not re.fullmatch(r"[+-]?[0-9]+", f):
        return None
    tile = int(f)
    return tile if -(2**31) <= tile < 2**31 else None


def dup_key(seq: str) -> str:
    """FastQC 0.12.1's duplication key: first 50bp if the read is longer than 50bp.

    Parameters
    ----------
    seq : str
        Read sequence.

    Returns
    -------
    key : str
        The key used in ``dup_counts``.
    """
    return seq[:50] if len(seq) > 50 else seq


def canonical(df: pl.DataFrame, table: str) -> pl.DataFrame:
    """Sort a table into canonical row order for comparisons.

    Parameters
    ----------
    df : polars.DataFrame
        One of the ``Tables`` frames.
    table : str
        Its attribute name, a key of :data:`SORT_KEYS`.

    Returns
    -------
    sorted_df : polars.DataFrame
        ``df`` sorted by the table's key columns.
    """
    return df.sort(SORT_KEYS[table])


def reference_tables(
    reads: Sequence[Read],
    cfg: Config | None = None,
    adapters: pl.DataFrame | None = None,
    filename: str = "test.fastq",
    chunk_start: ChunkStart | None = None,
) -> Tables:
    """Build ``Tables`` the slow, obvious way.

    Parameters
    ----------
    reads : sequence of Read
        Reads in file order (``flag`` is ignored: pass BAM reads already re-oriented;
        ``desc`` is used for tiles).
    cfg : Config, optional
        Only ``dup_unique_limit`` is used. ``None`` means ``Config()``.
    adapters : polars.DataFrame, optional
        ``None`` means the bundled default adapters.
    filename : str, default "test.fastq"
        Stored as ``Tables.filename``.
    chunk_start : ChunkStart, optional
        Reads before this chunk. ``None`` means ``ChunkStart()``.

    Returns
    -------
    tables : Tables
        All tables in canonical row order with the documented schemas.
    """
    cfg = cfg or Config()
    adapters = DEFAULT_ADAPTERS if adapters is None else adapters
    chunk_start = chunk_start or ChunkStart()
    start_index, read_offset = chunk_start.start_index, chunk_start.read_offset

    read_hist: Counter = Counter()
    pos_qual: Counter = Counter()
    pos_base: Counter = Counter()
    tile_sum: defaultdict = defaultdict(int)
    tile_n: defaultdict = defaultdict(int)
    adapter_pos: Counter = Counter()
    dup: dict[str, list[int]] = {}
    count_at_limit = None
    min_qchar = None
    split_pos: int | None = None
    tiles_disabled = False
    sampled = start_index

    for i, r in enumerate(reads):
        seq, qual = r.seq, r.qual
        upper = seq.upper()
        codes = [ord(c) for c in qual]
        if codes:
            m = min(codes)
            min_qchar = m if min_qchar is None else min(min_qchar, m)
        mean_qchar = sum(codes) // len(codes) if codes else 0
        gc = sum(1 for c in upper if c in "GC")
        n = upper.count("N")
        read_hist[(len(seq), gc, n, mean_qchar)] += 1

        for pos, (b, q) in enumerate(zip(upper, codes, strict=True), start=1):
            pos_qual[(pos, q)] += 1
            if b in "ACGTN":
                pos_base[(pos, b)] += 1

        if codes and not tiles_disabled:
            sampled += 1
            if sampled <= 10_000 or sampled % 10 == 0:
                header = tile_header_ref(r)
                if split_pos is None:
                    split_pos = tile_split_position_ref(header)
                tile = None if split_pos is None else parse_tile_ref(header, split_pos)
                if tile is None:
                    tiles_disabled = True
                else:
                    for pos, q in enumerate(codes, start=1):
                        tile_sum[(tile, pos)] += q
                        tile_n[(tile, pos)] += 1

        for name, ad_seq in adapters.iter_rows():
            p = upper.find(ad_seq)
            if p >= 0:
                adapter_pos[(name, p + 1)] += 1

        key = dup_key(upper)  # FastQC uppercases on read (FastQFile)
        if key in dup:
            dup[key][0] += 1
        elif count_at_limit is None:
            dup[key] = [1, read_offset + i]
            if len(dup) == cfg.dup_unique_limit:
                count_at_limit = read_offset + i + 1

    def frame(rows, schema, table) -> pl.DataFrame:
        return canonical(pl.DataFrame(rows, schema=schema, orient="row"), table)

    return Tables(
        read_hist=frame([(*k, v) for k, v in read_hist.items()], READ_HIST_SCHEMA, "read_hist"),
        pos_qual=frame([(*k, v) for k, v in pos_qual.items()], POS_QUAL_SCHEMA, "pos_qual"),
        pos_base=frame([(*k, v) for k, v in pos_base.items()], POS_BASE_SCHEMA, "pos_base"),
        tile_pos_qual=frame(
            []
            if tiles_disabled
            else [(t, p, tile_sum[(t, p)], tile_n[(t, p)]) for (t, p) in tile_sum],
            TILE_POS_QUAL_SCHEMA,
            "tile_pos_qual",
        ),
        adapter_pos=frame(
            [(*k, v) for k, v in adapter_pos.items()], ADAPTER_POS_SCHEMA, "adapter_pos"
        ),
        dup_counts=frame([(k, c, i) for k, (c, i) in dup.items()], DUP_COUNTS_SCHEMA, "dup_counts"),
        tile_split_position=None if tiles_disabled else split_pos,
        tiles_disabled=tiles_disabled,
        read_count_at_dup_limit=(
            read_offset + len(reads) if count_at_limit is None else count_at_limit
        ),
        total_reads=len(reads),
        min_qchar=min_qchar,
        filename=filename,
    )
