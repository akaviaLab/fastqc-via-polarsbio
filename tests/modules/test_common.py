"""Helpers shared by the QC modules."""

from __future__ import annotations

import pytest

from fastqc_pb.modules._common import grade_high_is_bad, grade_low_is_bad


@pytest.mark.parametrize(
    ("value", "status"),
    [(0, "pass"), (5, "pass"), (5.1, "warn"), (20, "warn"), (20.1, "fail")],
)
def test_grade_high_is_bad(value, status) -> None:
    """A value exactly at a threshold gets the milder grade."""
    assert grade_high_is_bad(value, warn=5, error=20) == status


@pytest.mark.parametrize(
    ("value", "status"),
    [(100, "pass"), (70, "pass"), (69.9, "warn"), (50, "warn"), (49.9, "fail")],
)
def test_grade_low_is_bad(value, status) -> None:
    """A value exactly at a threshold gets the milder grade."""
    assert grade_low_is_bad(value, warn=70, error=50) == status
