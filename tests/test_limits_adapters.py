"""limits.py and adapters.py."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest

from fastqc_pb.adapters import (
    Adapter,
    load_adapters,
    load_contaminants,
    parse_named_sequences,
)
from fastqc_pb.limits import (
    DEFAULT_LIMITS,
    DEFAULT_LIMITS_FILE,
    is_ignored,
    load_limits,
)


def fastqc_config_dir() -> Path | None:
    """FastQC's bundled Configuration/ directory, if FastQC is installed."""
    exe = Path(sys.executable).with_name("fastqc")
    exe = exe if exe.exists() else (Path(p) if (p := shutil.which("fastqc")) else None)
    if exe is None:
        return None
    cfg = exe.resolve().parent / "Configuration"
    return cfg if cfg.is_dir() else None


needs_fastqc = pytest.mark.skipif(fastqc_config_dir() is None, reason="FastQC not installed")


# ---------------------------------------------------------------- limits
def test_bundled_limits_file_equals_defaults() -> None:
    assert load_limits(str(DEFAULT_LIMITS_FILE)) == DEFAULT_LIMITS


@needs_fastqc
def test_defaults_equal_fastqc_limits() -> None:
    assert load_limits(fastqc_config_dir() / "limits.txt") == DEFAULT_LIMITS


def test_load_limits_formats(tmp_path) -> None:
    p = tmp_path / "limits.txt"
    p.write_text("# comment\n\nadapter\twarn\t3\nduplication  error  40.5\n  \nkmer\tignore\t0\n")
    lim = load_limits(p)
    assert lim["adapter"] == {"ignore": False, "warn": 3.0, "error": 10}
    assert lim["duplication"] == {"ignore": False, "warn": 70, "error": 40.5}
    assert lim["kmer"] == {"ignore": False, "warn": 2, "error": 5}
    assert lim["kmer"]["ignore"] is False
    assert lim["n_content"] == DEFAULT_LIMITS["n_content"]


def test_load_limits_ignore_is_bool(tmp_path) -> None:
    p = tmp_path / "limits.txt"
    p.write_text("adapter\tignore\t1\nkmer\tignore\t0\n")
    lim = load_limits(p)
    assert lim["adapter"]["ignore"] is True
    assert lim["kmer"]["ignore"] is False


@pytest.mark.parametrize(
    "bad",
    [
        "adapter warn\n",
        "adapter warn 5 extra\n",
        "adapter maybe 5\n",
        "adapter warn x\n",
        "adaptar warn five\n",
    ],
)
def test_load_limits_rejects(tmp_path, bad) -> None:
    p = tmp_path / "limits.txt"
    p.write_text(bad)
    with pytest.raises(ValueError):
        load_limits(p)


def test_load_limits_defaults_are_a_copy() -> None:
    a = load_limits()
    assert a == DEFAULT_LIMITS
    assert a is not DEFAULT_LIMITS
    a["adapter"]["warn"] = 99
    assert DEFAULT_LIMITS["adapter"]["warn"] == load_limits()["adapter"]["warn"]


def test_load_limits_override_merges(tmp_path) -> None:
    p = tmp_path / "limits.txt"
    p.write_text("adapter\twarn\t2\nkmer\tignore\t0\n")
    lim = load_limits(p)
    assert lim["adapter"] == {"ignore": False, "warn": 2.0, "error": 10}
    assert lim["kmer"]["ignore"] is False
    assert lim["duplication"] == DEFAULT_LIMITS["duplication"]
    assert load_limits(str(p)) == lim


def test_load_limits_missing_file(tmp_path) -> None:
    with pytest.raises(FileNotFoundError):
        load_limits(tmp_path / "nope.txt")


def test_is_ignored() -> None:
    lim = load_limits()
    assert is_ignored(lim, "kmer") is True
    assert is_ignored(lim, "adapter") is False
    assert is_ignored(lim, "not_a_module") is False
    assert is_ignored(lim, "quality_base_lower") is False  # no "ignore" entry


# ---------------------------------------------------------------- adapters / contaminants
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
