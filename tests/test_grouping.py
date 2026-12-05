"""grouping.py against FastQC 0.12.1's actual base groups."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from fastqc_pb.grouping import TOO_BIG_READ, base_groups, group_label, linear_interval

FASTQC_GROUPS = json.loads((Path(__file__).parent / "data" / "fastqc_base_groups.json").read_text())
FASTQC_LENGTHS = sorted(int(k) for k in FASTQC_GROUPS if not k.startswith("_"))


@pytest.mark.parametrize(
    ("max_len", "interval"),
    [(76, 2), (100, 2), (150, 5), (151, 5), (250, 5), (301, 5), (1000, 20), (1_000_000, 20_000)],
)
def test_linear_interval(max_len, interval) -> None:
    assert linear_interval(max_len) == interval


def test_linear_interval_too_large() -> None:
    """Test that a file larger than TOO_BIG_READ raises an error."""
    with pytest.raises(ValueError, match="Reads seem too big"):
        linear_interval(TOO_BIG_READ)


@pytest.mark.parametrize("max_len", FASTQC_LENGTHS)
def test_base_groups_match_fastqc(max_len) -> None:
    labels = [group_label(s, e) for s, e in base_groups(max_len)]
    assert labels == FASTQC_GROUPS[str(max_len)]


@pytest.mark.parametrize("max_len", [1, 9, 10, 50, 75])
def test_short_reads_not_grouped(max_len) -> None:
    assert base_groups(max_len) == [(i, i) for i in range(1, max_len + 1)]


def test_zero_length() -> None:
    assert base_groups(0) == []
    assert base_groups(0, nogroup=True) == []


@pytest.mark.parametrize("max_len", [76, 150, 1000])
def test_nogroup(max_len) -> None:
    assert base_groups(max_len, nogroup=True) == [(i, i) for i in range(1, max_len + 1)]


@pytest.mark.parametrize("max_len", [76, 77, 99, 150, 151, 199, 200, 250, 301, 999, 1000, 5000])
def test_groups_cover_range_without_gaps(max_len) -> None:
    groups = base_groups(max_len)
    assert groups[0][0] == 1
    assert groups[-1][1] == max_len
    for (s1, e1), (s2, _) in zip(groups, groups[1:], strict=False):
        assert s1 <= e1 and s2 == e1 + 1
    assert len(groups) < 75 + 1


def test_examples_from_docstring() -> None:
    g150 = base_groups(150)
    assert g150[:11] == [(i, i) for i in range(1, 10)] + [(10, 14), (15, 19)]
    assert g150[-2:] == [(145, 149), (150, 150)]
    g1000 = base_groups(1000)
    assert g1000[9:12] == [(10, 19), (20, 39), (40, 59)]
    assert g1000[-2:] == [(980, 999), (1000, 1000)]


@pytest.mark.parametrize(
    ("s", "e", "label"), [(7, 7, "7"), (10, 14, "10-14"), (150, 151, "150-151")]
)
def test_group_label(s, e, label) -> None:
    assert group_label(s, e) == label
