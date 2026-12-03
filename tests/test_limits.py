"""limits.py."""

from __future__ import annotations

import pytest

from fastqc_pb.limits import (
    DEFAULT_LIMITS,
    DEFAULT_LIMITS_FILE,
    is_ignored,
    load_limits,
)
from helpers.fastqc_install import fastqc_config_dir, needs_fastqc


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
        "adaptar warn 5\n",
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
    assert is_ignored(lim, "quality_base_lower") is False  # no "ignore" entry
    with pytest.raises(KeyError):
        assert is_ignored(lim, "not_a_module")
