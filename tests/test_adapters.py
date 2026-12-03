"""adapters.py: adapter and contaminant lists."""

from __future__ import annotations

import pytest

from fastqc_pb.adapters import (
    Adapter,
    load_adapters,
    load_contaminants,
    parse_named_sequences,
)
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
    adapters = load_adapters()
    assert [a.name for a in adapters] == FASTQC_ADAPTER_NAMES
    assert adapters[0] == Adapter("Illumina Universal Adapter", "AGATCGGAAGAG")
    assert all(len(a.seq) == 12 for a in adapters)


@needs_fastqc
def test_default_adapters_equal_fastqc_list() -> None:
    fastqc = parse_named_sequences((fastqc_config_dir() / "adapter_list.txt").read_text())
    assert fastqc == load_adapters()


@needs_fastqc
def test_parse_fastqc_contaminant_list() -> None:
    contaminants = load_contaminants(fastqc_config_dir() / "contaminant_list.txt")
    assert len(contaminants) > 100
    assert all(c.name and c.seq == c.seq.upper() for c in contaminants)


def test_default_contaminants() -> None:
    contaminants = load_contaminants()
    assert contaminants
    assert all(set(c.seq) <= set("ACGTN") for c in contaminants)


def test_parse_named_sequences_rules() -> None:
    text = "# header\n\nMy Adapter\t\t\t acgtacgt \n  Other  \tGGGG\n"
    assert parse_named_sequences(text) == [
        Adapter("My Adapter", "ACGTACGT"),
        Adapter("Other", "GGGG"),
    ]


def test_parse_named_sequences_rejects_single_field() -> None:
    with pytest.raises(ValueError):
        parse_named_sequences("OnlyAName\n")


def test_load_adapters_custom(tmp_path) -> None:
    p = tmp_path / "ad.txt"
    p.write_text("A1\tAAAACCCCGGGG\nA2\tTTTT\n")
    assert load_adapters(p) == [Adapter("A1", "AAAACCCCGGGG"), Adapter("A2", "TTTT")]
    assert load_adapters(str(p)) == load_adapters(p)
