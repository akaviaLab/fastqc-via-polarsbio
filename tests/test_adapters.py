"""adapters.py: adapter and contaminant lists."""

from __future__ import annotations

import pytest
from polars.testing import assert_frame_equal

from fastqc_pb.adapters import NAMED_SEQUENCES_SCHEMA, parse_named_sequences, read_named_sequences
from fastqc_pb.config import DEFAULT_ADAPTERS_FILE, DEFAULT_CONTAMINANTS_FILE
from helpers.fastqc_install import fastqc_config_dir, needs_fastqc

FASTQC_ADAPTER_NAMES = [
    "Illumina Universal Adapter",
    "Illumina Small RNA 3' Adapter",
    "Illumina Small RNA 5' Adapter",
    "Nextera Transposase Sequence",
    "PolyA",
    "PolyG",
]


def test_default_adapters() -> None:
    adapters = read_named_sequences(DEFAULT_ADAPTERS_FILE)
    assert dict(adapters.schema) == NAMED_SEQUENCES_SCHEMA
    assert adapters["name"].to_list() == FASTQC_ADAPTER_NAMES
    assert adapters.row(0) == ("Illumina Universal Adapter", "AGATCGGAAGAG")
    assert (adapters["seq"].str.len_chars() == 12).all()


@needs_fastqc
def test_default_adapters_equal_fastqc_list() -> None:
    fastqc = parse_named_sequences((fastqc_config_dir() / "adapter_list.txt").read_text())  # pyright: ignore[reportOptionalOperand]
    assert_frame_equal(fastqc, read_named_sequences(DEFAULT_ADAPTERS_FILE))


@needs_fastqc
def test_parse_fastqc_contaminant_list() -> None:
    contaminants = read_named_sequences(fastqc_config_dir() / "contaminant_list.txt")  # pyright: ignore[reportOptionalOperand]
    assert contaminants.height > 100
    assert all(name and seq == seq.upper() for name, seq in contaminants.iter_rows())


def test_default_contaminants() -> None:
    contaminants = read_named_sequences(DEFAULT_CONTAMINANTS_FILE)
    assert contaminants.height > 0
    assert all(set(seq) <= set("ACGTN") for seq in contaminants["seq"])


def test_parse_named_sequences_rules() -> None:
    text = "# header\n\nMy Adapter\t\t\t acgtacgt \n  Other  \tGGGG\n"
    got = parse_named_sequences(text)
    assert dict(got.schema) == NAMED_SEQUENCES_SCHEMA
    assert got.rows() == [("My Adapter", "ACGTACGT"), ("Other", "GGGG")]


def test_parse_named_sequences_empty() -> None:
    got = parse_named_sequences("# only a comment\n\n")
    assert got.height == 0
    assert dict(got.schema) == NAMED_SEQUENCES_SCHEMA


def test_parse_named_sequences_rejects_single_field() -> None:
    with pytest.raises(ValueError, match="expected 2 fields"):
        parse_named_sequences("OnlyAName\n")


def test_read_named_sequences_custom(tmp_path) -> None:
    p = tmp_path / "ad.txt"
    p.write_text("A1\tAAAACCCCGGGG\nA2\tTTTT\n")
    assert read_named_sequences(p).rows() == [("A1", "AAAACCCCGGGG"), ("A2", "TTTT")]
    assert_frame_equal(read_named_sequences(str(p)), read_named_sequences(p))
