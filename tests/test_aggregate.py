"""aggregate.py: compute_tables against the pure-Python reference, FastQC's per-read
rules, and merge_tables (marker ``merge``)."""

from __future__ import annotations

import polars as pl
import pytest
from polars.testing import assert_frame_equal

from fastqc_pb.aggregate import (
    ADAPTER_POS_SCHEMA,
    DUP_COUNTS_SCHEMA,
    POS_BASE_SCHEMA,
    POS_QUAL_SCHEMA,
    READ_HIST_SCHEMA,
    TILE_POS_QUAL_SCHEMA,
    ChunkStart,
    Tables,
    compute_tables,
    get_tile_header,
    get_tile_split_position,
    merge_tables,
    parse_tile,
)
from fastqc_pb.config import Config
from fastqc_pb.reader import Encoding, scan_reads
from helpers.fastq import Read, phred
from helpers.reference import (
    DEFAULT_ADAPTERS,
    SORT_KEYS,
    canonical,
    named_sequences,
    reference_tables,
)
from helpers.synthetic import FILES

TABLES = list(SORT_KEYS)
SCHEMAS = {
    "read_hist": READ_HIST_SCHEMA,
    "pos_qual": POS_QUAL_SCHEMA,
    "pos_base": POS_BASE_SCHEMA,
    "tile_pos_qual": TILE_POS_QUAL_SCHEMA,
    "adapter_pos": ADAPTER_POS_SCHEMA,
    "dup_counts": DUP_COUNTS_SCHEMA,
}


def tables_from_reads(
    write_reads, reads, cfg=None, adapters=None, chunk_start=None, name="r.fastq"
) -> Tables:
    """compute_tables on reads written to a temp FASTQ."""
    path = write_reads(reads, name)
    return compute_tables(
        scan_reads(path),
        cfg or Config(),
        DEFAULT_ADAPTERS if adapters is None else adapters,
        name,
        chunk_start,
    )


def assert_tables_equal(got: Tables, want: Tables) -> None:
    for t in TABLES:
        g, w = getattr(got, t), getattr(want, t)
        assert dict(g.schema) == SCHEMAS[t], f"{t} schema"
        try:
            assert_frame_equal(canonical(g, t), canonical(w, t), check_row_order=True)
        except AssertionError as e:
            raise AssertionError(f"{t}: {e}") from e
    assert got.tile_split_position == want.tile_split_position
    assert got.tiles_disabled == want.tiles_disabled
    assert got.read_count_at_dup_limit == want.read_count_at_dup_limit
    assert got.total_reads == want.total_reads
    assert got.min_qchar == want.min_qchar
    assert got.filename == want.filename


# ---------------------------------------------------------------- whole fixtures
@pytest.mark.parametrize("fname", list(FILES))
def test_compute_tables_matches_reference(synthetic_dir, fname) -> None:
    builder, _ = FILES[fname]
    got = compute_tables(scan_reads(synthetic_dir / fname), Config(), DEFAULT_ADAPTERS, fname)
    assert_tables_equal(got, reference_tables(builder(), filename=fname))


def test_schemas_on_empty_tables(write_reads) -> None:
    """Tables with no rows still have the documented schemas (no tiles, no adapters)."""
    t = tables_from_reads(write_reads, [Read("plain", "ACGT", phred(30, 4))])
    assert t.tile_pos_qual.height == 0
    assert t.adapter_pos.height == 0
    for name in TABLES:
        assert dict(getattr(t, name).schema) == SCHEMAS[name], name


# ---------------------------------------------------------------- per-read rules
def test_read_hist_mean_qchar_is_floored(write_reads) -> None:
    reads = [
        Read("a", "ACGT", phred([30, 30, 30, 31])),  # mean code 63.25 -> 63
        Read("b", "GGCN", phred([20, 21, 20, 21])),  # mean code 53.5 -> 53
        Read("c", "", ""),  # length 0 -> (0, 0, 0, 0)
    ]
    t = tables_from_reads(write_reads, reads)
    rows = set(
        t.read_hist.select("length", "gc_count", "n_count", "mean_qchar", "count").iter_rows()
    )
    assert rows == {(4, 2, 0, 63, 1), (4, 3, 1, 53, 1), (0, 0, 0, 0, 1)}


def test_pos_base_uppercases_and_ignores_other_chars(write_reads) -> None:
    reads = [Read("a", "acgtnRY", phred(30, 7))]
    t = tables_from_reads(write_reads, reads)
    rows = set(t.pos_base.iter_rows())
    assert rows == {(1, "A", 1), (2, "C", 1), (3, "G", 1), (4, "T", 1), (5, "N", 1)}
    assert t.pos_qual.height == 7  # qualities are counted at every position


def test_pos_qual_counts_raw_codes(write_reads) -> None:
    reads = [Read("a", "AC", "I#"), Read("b", "AC", "I!")]
    t = tables_from_reads(write_reads, reads)
    assert set(t.pos_qual.iter_rows()) == {(1, 73, 2), (2, 35, 1), (2, 33, 1)}
    assert t.min_qchar == 33


def test_scalars(write_reads) -> None:
    reads = [Read(f"r{i}", "ACGT", phred(30, 4)) for i in range(7)]
    t = tables_from_reads(write_reads, reads, name="sample.fastq")
    assert t.total_reads == 7
    assert t.filename == "sample.fastq"
    assert t.min_qchar == 63


@pytest.mark.parametrize(
    ("name", "desc", "header"),
    [
        ("r1", None, "r1"),
        ("r1", "", "r1"),
        ("ERR1.5", "NS5:121:HK3:2:21208:10793:15304/1", "ERR1.5 NS5:121:HK3:2:21208:10793:15304/1"),
    ],
)
def test_get_tile_header(name, desc, header) -> None:
    lf = pl.LazyFrame(
        {"name": [name], "description": [desc]},
        schema={"name": pl.String, "description": pl.String},
    )
    assert lf.select(get_tile_header()).collect().item() == header


@pytest.mark.parametrize(
    ("header", "split"),
    [
        ("SIM:1:FCX:1:1101:1000:2000", 4),
        ("SIM:1:FCX:1:2204:10:20 1:N:0:ATCACG", 4),
        ("ERR1.5 NS5:121:HK3:2:21208:10793:15304/1", 4),
        ("HWI:1:2101:100:200", 2),
        ("HWI:1:2101:100:200:extra", 2),
        ("a:b:c:d", None),
        ("read1", None),
        ("", None),
    ],
)
def test_get_tile_split_position(header, split) -> None:
    assert get_tile_split_position(header) == split


@pytest.mark.parametrize(
    ("header", "split", "tile"),
    [
        ("SIM:1:FCX:1:1101:1000:2000", 4, 1101),
        ("ERR1.5 NS5:121:HK3:2:21208:10793:15304/1", 4, 21208),
        ("HWI:1:2101:100:200", 2, 2101),
        ("X:1:F:1:011:1:1", 4, 11),
        ("X:1:F:1:-3:1:1", 4, -3),
        ("A:B:C:D:E:F:G", 4, None),  # not an integer
        ("X:1:F:1: 11:1:1", 4, None),  # Java parseInt rejects spaces
        ("HWI:1:2101:100:200", 4, 200),
        ("HWI:1:2101:100", 4, None),  # too few fields
        ("X:1:F:1:+11:1:1", 4, 11),  # Java parseInt accepts a leading +
        ("X:1:F:1:11 :1:1", 4, None),  # trailing space
        ("X:1:F:1:2147483647:1:1", 4, 2147483647),  # Java int max
        ("X:1:F:1:2147483648:1:1", 4, None),  # overflows a Java int
        ("X:1:F:1:1_1:1:1", 4, None),  # Python int() would accept this
        ("X:1:F:1:11:1:1", None, None),  # no split position
    ],
)
def test_parse_tile(header, split, tile) -> None:
    lf = pl.LazyFrame({"header": [header]})
    got = lf.select(parse_tile(pl.col("header"), split)).collect()
    assert got.dtypes == [pl.Int32]
    assert got.item() == tile


def test_parse_tile_vectorized() -> None:
    headers = ["I:1:F:1:11:1:1", "I:1:F:1:x:1:1", "short", "I:1:F:1:12:1:1"]
    got = pl.LazyFrame({"header": headers}).select(parse_tile(pl.col("header"), 4)).collect()
    assert got.to_series().to_list() == [11, None, None, 12]


def test_tile_table_values(write_reads) -> None:
    reads = [
        Read("I:1:F:1:11:1:1", "AC", phred([30, 20])),
        Read("I:1:F:1:11:1:2", "AC", phred([10, 20])),
        Read("I:1:F:1:12:1:3", "A", phred([40])),
    ]
    t = tables_from_reads(write_reads, reads)
    rows = set(t.tile_pos_qual.iter_rows())
    assert rows == {(11, 1, 63 + 43, 2), (11, 2, 53 + 53, 2), (12, 1, 73, 1)}
    assert t.tile_split_position == 4 and t.tiles_disabled is False


def test_tile_from_description(write_reads) -> None:
    reads = [
        Read(f"SRR1.{i}", "A", phred(30, 1), desc=f"M:1:F:2:{2101 + i % 2}:5:6/1") for i in range(4)
    ]
    t = tables_from_reads(write_reads, reads)
    assert set(t.tile_pos_qual.select("tile", "count").iter_rows()) == {(2101, 2), (2102, 2)}


@pytest.mark.parametrize(
    "names",
    [
        ["plain1", "I:1:F:1:11:1:1"],  # first sampled read has no tile: never enabled
        ["I:1:F:1:11:1:1", "no_tile"],  # later read lacks the field
        ["I:1:F:1:11:1:1", "I:1:F:1:XX:1:1"],  # later tile not an integer
    ],
)
def test_tiles_disabled(write_reads, names) -> None:
    reads = [Read(n, "AC", phred(30, 2)) for n in names]
    t = tables_from_reads(write_reads, reads)
    assert t.tiles_disabled is True
    assert t.tile_pos_qual.height == 0


def test_tile_split_fixed_by_first_read(write_reads) -> None:
    # first read decides field 2 (5 fields); a later 7-field name still uses field 2 (-> 9, not 11)
    reads = [Read("H:1:31:5:6", "A", phred(30, 1)), Read("I:1:9:1:11:1:1", "A", phred(30, 1))]
    t = tables_from_reads(write_reads, reads)
    assert t.tile_split_position == 2
    assert set(t.tile_pos_qual.select("tile", "count").iter_rows()) == {(31, 1), (9, 1)}


def _tile_reads(n) -> list[Read]:
    return [Read(f"I:1:F:1:7:{i}:0", "A", phred(30, 1)) for i in range(n)]


def test_tile_sampling_after_10000_reads(write_reads) -> None:
    t = tables_from_reads(write_reads, _tile_reads(10_050))
    # reads 1..10000 all counted, then 10010, 10020, ..., 10050
    assert t.tile_pos_qual["count"].to_list() == [10_005]


def test_tile_sampling_uses_start_index(write_reads) -> None:
    t = tables_from_reads(write_reads, _tile_reads(10_050), chunk_start=ChunkStart(start_index=5))
    # global indices 6..10055: 6..10000 (9995 reads) + 10010..10050 (5 reads)
    assert t.tile_pos_qual["count"].to_list() == [10_000]


def test_tile_sampling_skips_empty_reads(write_reads) -> None:
    reads = _tile_reads(10_000) + [Read("I:1:F:1:7:0:0", "", "")] * 5 + _tile_reads(10)
    t = tables_from_reads(write_reads, reads)
    # empty reads are not counted: the last 10 are indices 10001..10010, so only 10010 is used
    assert t.tile_pos_qual["count"].to_list() == [10_001]


# Which reads FastQC samples, pinned down by a single "marker" read in its own tile (tile 2)
# among tile-1 reads: the marker's tile appears iff that read is sampled. Checked against
# FastQC 0.12.1 on the same toy files (count = 1-based index among non-empty reads):
# sampled iff count <= 10000 or count % 10 == 0. Read counts alone can't catch an
# off-by-one in the stride (rows 10001, 10011, ... give as many reads as 10009, 10019, ...).
def _marker_reads(n: int, marker: int) -> list[Read]:
    """``n`` tile-1 reads; the one at 1-based position ``marker`` is in tile 2."""
    return [
        Read(f"I:1:F:1:{2 if i == marker else 1}:{i}:0", "A", phred(30, 1)) for i in range(1, n + 1)
    ]


def _marker_sampled(t: Tables) -> bool:
    return 2 in t.tile_pos_qual["tile"].to_list()


@pytest.mark.parametrize(
    ("marker", "sampled"),
    [
        (9_999, True),
        (10_000, True),
        (10_001, False),
        (10_002, False),
        (10_009, False),
        (10_010, True),
        (10_011, False),
        (10_020, True),
    ],
)
def test_tile_sampling_marker(write_reads, marker, sampled) -> None:
    t = tables_from_reads(write_reads, _marker_reads(10_040, marker))
    assert _marker_sampled(t) is sampled


@pytest.mark.parametrize(
    ("start_index", "marker", "sampled"),
    [
        # global count = start_index + marker
        (5, 9_995, True),  # 10000
        (5, 9_996, False),  # 10001
        (5, 10_004, False),  # 10009
        (5, 10_005, True),  # 10010
        # chunk starting past 10000: shorter than the global index, so no out-of-bounds
        (12_000, 9, False),  # 12009
        (12_000, 10, True),  # 12010
        (12_000, 11, False),  # 12011
        (12_003, 7, True),  # 12010
    ],
)
def test_tile_sampling_marker_with_start_index(write_reads, start_index, marker, sampled) -> None:
    reads = _marker_reads(max(marker + 10, 30), marker)
    t = tables_from_reads(write_reads, reads, chunk_start=ChunkStart(start_index=start_index))
    assert _marker_sampled(t) is sampled


def test_tile_sampling_marker_after_empty_read(write_reads) -> None:
    # FastQC 0.12.1: an empty read first does not shift the count, so read 10010 is sampled
    reads = [Read("I:1:F:1:1:0:0", "", "")] + _marker_reads(10_040, 10_010)
    t = tables_from_reads(write_reads, reads)
    assert _marker_sampled(t)


# Which headers FastQC 0.12.1 reads: only those of sampled (non-empty) reads. The split
# position comes from the first sampled read, and unsampled or empty reads can neither
# change it nor disable the module. Each case was checked against FastQC on the same reads.
def _tile7_reads(n: int) -> list[Read]:
    return [Read(f"I:1:F:1:7:{i}:0", "A", phred(30, 1)) for i in range(1, n + 1)]


@pytest.mark.parametrize("name", ["H:1:31:5:6", "plain"])
def test_tile_split_ignores_empty_first_read(write_reads, name) -> None:
    # an empty first read with a 5-field (split 2) or tile-less name is skipped
    t = tables_from_reads(write_reads, [Read(name, "", "")] + _tile7_reads(50))
    assert t.tile_split_position == 4 and t.tiles_disabled is False
    assert set(t.tile_pos_qual["tile"].to_list()) == {7}


@pytest.mark.parametrize(
    ("odd_at", "name", "disabled", "tiles"),
    [
        # read 10001 is not sampled: its header is never looked at
        (10_001, "plain", False, {7}),
        (10_001, "I:1:F:1:XX:1:1", False, {7}),
        (10_001, "H:1:31:5:6", False, {7}),
        # read 10010 is sampled: parsed with the first read's split (field 4)
        (10_010, "plain", True, set()),
        (10_010, "I:1:F:1:XX:1:1", True, set()),
        (10_010, "H:1:31:5:6", False, {6, 7}),
    ],
)
def test_tile_headers_of_unsampled_reads_ignored(
    write_reads, odd_at, name, disabled, tiles
) -> None:
    reads = _tile7_reads(10_040)
    reads[odd_at - 1] = Read(name, "A", phred(30, 1))
    t = tables_from_reads(write_reads, reads)
    assert t.tiles_disabled is disabled
    assert set(t.tile_pos_qual["tile"].to_list()) == tiles


@pytest.mark.parametrize(
    ("start_index", "split", "tiles"),
    [
        # global count 1 is sampled: the 5-field first read decides (field 2 -> 31, then "F"
        # of the 7-field names is not an int, so tiles are disabled)
        (0, 2, None),
        # global count 12001 is not sampled: the first sampled read is the 7-field one at 12010
        (12_000, 4, {7}),
    ],
)
def test_tile_split_from_first_sampled_read_in_chunk(
    write_reads, start_index, split, tiles
) -> None:
    reads = [Read("H:1:31:5:6", "A", phred(30, 1))] + _tile7_reads(29)
    t = tables_from_reads(write_reads, reads, chunk_start=ChunkStart(start_index=start_index))
    assert t.tile_split_position == split
    assert t.tiles_disabled is (tiles is None)
    assert set(t.tile_pos_qual["tile"].to_list()) == (tiles or set())


def test_adapter_first_occurrence_only(write_reads) -> None:
    ad = "AGATCGGAAGAG"
    reads = [
        Read("twice", "TT" + ad + "C" + ad, phred(30, 27)),  # first at position 3
        Read("once", "C" * 10 + ad, phred(30, 22)),  # position 11
        Read("none", "C" * 22, phred(30, 22)),
    ]
    t = tables_from_reads(write_reads, reads, adapters=named_sequences(("U", ad)))
    assert set(t.adapter_pos.iter_rows()) == {("U", 3, 1), ("U", 11, 1)}


def test_adapter_names_follow_list(write_reads) -> None:
    reads = [Read("a", "A" * 15, phred(30, 15)), Read("g", "CC" + "G" * 13, phred(30, 15))]
    t = tables_from_reads(write_reads, reads)
    assert set(t.adapter_pos.iter_rows()) == {("PolyA", 1, 1), ("PolyG", 3, 1)}


# Toy adapters where C overlaps the end of A; checked against FastQC 0.12.1
# (see tests/modules/test_adapter_content.py for its output on these reads).
TOY_ADAPTERS = named_sequences(("A", "AAAACCCC"), ("B", "GGGGTTTT"), ("C", "CCCCGGGG"))


def test_adapter_each_counted_independently(write_reads) -> None:
    """A read with several adapters counts once for each, even when they overlap."""
    reads = [
        Read("a_b", "AAAACCCC" + "TTTT" + "GGGGTTTT" + "TTTT", phred(30, 24)),
        Read("a_c_b", "AAAACCCCGGGGTTTT" + "T" * 8, phred(30, 24)),  # C inside A..B
        Read("none", "T" * 24, phred(30, 24)),
    ]
    t = tables_from_reads(write_reads, reads, adapters=TOY_ADAPTERS)
    assert sorted(t.adapter_pos.iter_rows()) == [
        ("A", 1, 2),
        ("B", 9, 1),
        ("B", 13, 1),
        ("C", 5, 1),
    ]


def test_adapter_matches_lowercase(write_reads) -> None:
    reads = [Read("lower", "aaaacccc" + "T" * 12, phred(30, 20))]
    t = tables_from_reads(write_reads, reads, adapters=TOY_ADAPTERS)
    assert t.adapter_pos.rows() == [("A", 1, 1)]


def test_adapter_no_mismatches_or_wildcards(write_reads) -> None:
    reads = [
        Read("n", "AAAANCCC" + "T" * 12, phred(30, 20)),
        Read("mismatch", "AAAAGCCC" + "T" * 12, phred(30, 20)),
        Read("short", "AAAACCC", phred(30, 7)),  # shorter than the adapter
    ]
    t = tables_from_reads(write_reads, reads, adapters=TOY_ADAPTERS)
    assert t.adapter_pos.height == 0


def test_adapter_read_order_does_not_matter(write_reads) -> None:
    reads = [Read("short", "AAAACCCCTT", phred(30, 10))] + [
        Read(f"t{i}", "T" * 20, phred(30, 20)) for i in range(3)
    ]
    fwd = tables_from_reads(write_reads, reads, adapters=TOY_ADAPTERS, name="f.fastq")
    rev = tables_from_reads(write_reads, reads[::-1], adapters=TOY_ADAPTERS, name="r.fastq")
    assert fwd.adapter_pos.rows() == rev.adapter_pos.rows() == [("A", 1, 1)]


def test_dup_key_truncation(write_reads) -> None:
    s50, s51 = "A" * 25 + "C" * 25, "G" * 50 + "T"
    reads = [
        Read("a", s50, phred(30, 50)),  # 50bp: kept whole
        Read("b", s51, phred(30, 51)),  # 51bp: first 50bp
        Read("c", "G" * 50 + "A" * 30, phred(30, 80)),  # same first 50bp as s51
    ]
    t = tables_from_reads(write_reads, reads)
    assert list(t.dup_counts.iter_rows()) == [(s50, 1, 0), ("G" * 50, 2, 1)]


def test_dup_unique_limit(write_reads) -> None:
    seqs = ["AAAA", "CCCC", "AAAA", "GGGG", "TTTT", "AAAA", "CCCC", "ACGT"]
    reads = [Read(f"r{i}", s, phred(30, 4)) for i, s in enumerate(seqs)]
    t = tables_from_reads(write_reads, reads, cfg=Config(dup_unique_limit=3))
    # AAAA, CCCC, GGGG tracked; the limit is reached at read 4; TTTT/ACGT never tracked
    assert list(t.dup_counts.iter_rows()) == [("AAAA", 3, 0), ("CCCC", 2, 1), ("GGGG", 1, 3)]
    assert t.read_count_at_dup_limit == 4
    assert t.total_reads == 8


def test_dup_limit_not_reached(write_reads) -> None:
    reads = [Read(f"r{i}", s, phred(30, 4)) for i, s in enumerate(["AAAA", "AAAA", "CCCC"])]
    t = tables_from_reads(write_reads, reads)
    assert t.read_count_at_dup_limit == 3


def test_read_count_at_dup_limit_uses_read_offset(write_reads) -> None:
    seqs = ["AAAA", "CCCC", "AAAA", "GGGG", "TTTT"]
    reads = [Read(f"r{i}", s, phred(30, 4)) for i, s in enumerate(seqs)]
    reached = tables_from_reads(
        write_reads, reads, cfg=Config(dup_unique_limit=3), chunk_start=ChunkStart(read_offset=100)
    )
    assert reached.read_count_at_dup_limit == 104  # GGGG is the 4th read of this chunk
    not_reached = tables_from_reads(write_reads, reads, chunk_start=ChunkStart(read_offset=100))
    assert not_reached.read_count_at_dup_limit == 105  # the chunk's last read


def test_read_count_at_dup_limit_read_offset_beyond_uint32(write_reads) -> None:
    """The row index is UInt32; adding a large ``read_offset`` must not wrap around."""
    reads = [Read(f"r{i}", s, phred(30, 4)) for i, s in enumerate(["AAAA", "CCCC"])]
    t = tables_from_reads(
        write_reads,
        reads,
        cfg=Config(dup_unique_limit=2),
        chunk_start=ChunkStart(read_offset=2**32 - 1),
    )
    assert t.read_count_at_dup_limit == 2**32 + 1


def test_start_index_and_read_offset_are_independent(write_reads) -> None:
    """A later chunk of a file whose earlier chunks held empty reads: the two offsets
    differ (non-empty reads vs all reads), and each drives only its own table."""
    seqs = ["A", "C", "A", "G"] + ["A"] * 10_046  # 3rd distinct seq at the 4th read
    reads = [Read(f"I:1:F:1:7:{i}:0", s, phred(30, 1)) for i, s in enumerate(seqs)]
    cfg = Config(dup_unique_limit=3)
    got = tables_from_reads(
        write_reads, reads, cfg=cfg, chunk_start=ChunkStart(start_index=5, read_offset=12)
    )
    want = reference_tables(
        reads, cfg, filename="r.fastq", chunk_start=ChunkStart(start_index=5, read_offset=12)
    )
    assert want.read_count_at_dup_limit == 16
    assert want.tile_pos_qual["count"].to_list() == [10_000]  # 9995 + 5, as with start 5
    assert_tables_equal(got, want)


def test_dup_key_is_uppercased(write_reads) -> None:
    reads = [Read("a", "acgt", phred(30, 4)), Read("b", "ACGT", phred(30, 4))]
    t = tables_from_reads(write_reads, reads)
    assert list(t.dup_counts.iter_rows()) == [("ACGT", 2, 0)]


# ---------------------------------------------------------------- Tables properties
def test_encoding_property() -> None:
    t = reference_tables([Read("a", "AC", "?5")])
    assert t.encoding == Encoding("Sanger / Illumina 1.9", 33)
    t64 = reference_tables([Read("a", "AC", "hB")])
    assert t64.encoding == Encoding("Illumina 1.5", 64)
    # No qualities: FastQC 0.12.1 reports Illumina 1.5 (checked with fastqc).
    empty = reference_tables([Read("a", "", "")])
    assert empty.encoding == Encoding("Illumina 1.5", 64)
    assert reference_tables([]).encoding == Encoding("Illumina 1.5", 64)


def test_max_length_property() -> None:
    t = reference_tables([Read("a", "ACGTA", "?????"), Read("b", "AC", "??"), Read("c", "", "")])
    assert t.max_length == 5
    assert reference_tables([]).max_length == 0


# ---------------------------------------------------------------- merge_tables
def _split_merge(reads, k, cfg=None) -> Tables:
    cfg = cfg or Config()
    a = reference_tables(reads[:k], cfg, filename="x.fastq")
    nonempty_before = sum(1 for r in reads[:k] if r.qual)
    b = reference_tables(
        reads[k:],
        cfg,
        filename="x.fastq",
        chunk_start=ChunkStart(start_index=nonempty_before, read_offset=k),
    )
    return merge_tables(a, b, cfg)


@pytest.mark.merge
@pytest.mark.parametrize(
    "fname",
    [
        "sra_tiles.fastq",
        "uniform_q30.fastq",
        "mixed_lengths.fastq",
        "illumina_tiles.fastq",
        "adapter_tail.fastq",
        "duplicates.fastq",
        "phred64.fastq",
    ],
)
@pytest.mark.parametrize("frac", [0.0, 0.3, 0.5, 1.0])
def test_merge_equals_whole(fname, frac) -> None:
    reads = FILES[fname][0]()
    k = int(len(reads) * frac)
    assert_tables_equal(_split_merge(reads, k), reference_tables(reads, filename="x.fastq"))


@pytest.mark.merge
def test_merge_tiles_beyond_10000_reads_exact() -> None:
    reads = _tile_reads(10_050)
    assert_tables_equal(_split_merge(reads, 6_000), reference_tables(reads, filename="x.fastq"))


@pytest.mark.merge
@pytest.mark.parametrize(
    ("names_a", "names_b", "disabled"),
    [
        (["I:1:F:1:11:1:1"], ["I:1:F:1:12:1:1"], False),
        (["I:1:F:1:11:1:1"], ["no_tile"], True),  # b disabled -> merged disabled
        (["no_tile"], ["I:1:F:1:12:1:1"], True),  # a disabled -> merged disabled
        (["I:1:F:1:11:1:1"], ["H:1:31:5:6"], True),  # different split positions
        ([], ["I:1:F:1:12:1:1"], False),  # a never sampled a read
    ],
)
def test_merge_tile_state(names_a, names_b, disabled) -> None:
    reads = [Read(n, "A", phred(30, 1)) for n in names_a + names_b]
    m = _split_merge(reads, len(names_a))
    assert m.tiles_disabled is disabled
    assert (m.tile_pos_qual.height == 0) is disabled
    if not disabled:
        assert m.tile_split_position == 4
        assert_tables_equal(m, reference_tables(reads, filename="x.fastq"))


@pytest.mark.merge
def test_merge_dup_exact_below_limit() -> None:
    seqs = ["AAAA", "CCCC", "AAAA", "GGGG", "CCCC"]
    reads = [Read(f"r{i}", s, phred(30, 4)) for i, s in enumerate(seqs)]
    cfg = Config(dup_unique_limit=3)
    assert_tables_equal(
        _split_merge(reads, 2, cfg), reference_tables(reads, cfg, filename="x.fastq")
    )


@pytest.mark.merge
def test_merge_dup_respects_limit() -> None:
    """Beyond the limit the merge is approximate, but it never tracks more than the limit
    and keeps everything ``a`` tracked."""
    cfg = Config(dup_unique_limit=3)
    a = reference_tables([Read("r", s, phred(30, 4)) for s in ["AAAA", "CCCC"]], cfg)
    b = reference_tables(
        [Read("r", s, phred(30, 4)) for s in ["GGGG", "TTTT", "AAAA"]],
        cfg,
        chunk_start=ChunkStart(start_index=2, read_offset=2),
    )
    m = merge_tables(a, b, cfg)
    counts = dict(m.dup_counts.select("seq", "count").iter_rows())
    assert len(counts) == 3
    assert counts["AAAA"] == 2 and counts["CCCC"] == 1
    assert m.total_reads == 5


@pytest.mark.merge
def test_merge_does_not_mutate_inputs() -> None:
    reads = FILES["uniform_q30.fastq"][0]()
    a = reference_tables(reads[:50])
    b = reference_tables(reads[50:], chunk_start=ChunkStart(start_index=50, read_offset=50))
    a_before = a.pos_qual.clone()
    merge_tables(a, b, Config())
    assert_frame_equal(a.pos_qual, a_before)
    assert a.total_reads == 50


@pytest.mark.merge
def test_merge_min_qchar_and_filename() -> None:
    a = reference_tables([Read("a", "A", "I")], filename="first.fq")
    b = reference_tables(
        [Read("b", "A", "#")],
        filename="second.fq",
        chunk_start=ChunkStart(start_index=1, read_offset=1),
    )
    m = merge_tables(a, b, Config())
    assert m.min_qchar == 35
    assert m.filename == "first.fq"
    assert isinstance(m.pos_qual, pl.DataFrame)
