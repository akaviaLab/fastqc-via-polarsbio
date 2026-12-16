"""Tests for ``fastqc_pb.config``."""

from __future__ import annotations

import pytest

from fastqc_pb.config import Config


def test_default_dup_unique_limit() -> None:
    assert Config().dup_unique_limit == 100_000


@pytest.mark.parametrize("limit", [0, -1])
def test_dup_unique_limit_below_one_raises(limit) -> None:
    with pytest.raises(ValueError, match="dup_unique_limit"):
        Config(dup_unique_limit=limit)


def test_dup_unique_limit_of_one_is_allowed() -> None:
    assert Config(dup_unique_limit=1).dup_unique_limit == 1
