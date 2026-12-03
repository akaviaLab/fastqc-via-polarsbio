"""report/fastqc_text.py: fastqc_data.txt and summary.txt formats."""

from __future__ import annotations

import math

import polars as pl
import pytest

from fastqc_pb.report.fastqc_text import (
    FASTQC_COMPAT_VERSION,
    format_value,
    render_fastqc_data,
    render_summary,
)
from fastqc_pb.types import ModuleResult
from helpers.fastqc_parser import parse_fastqc_data
from helpers.golden_results import results_from_report


@pytest.mark.parametrize(
    ("value", "text"),
    [
        (30.0, "30.0"),
        (23.039857142857144, "23.039857142857144"),
        (33.33333333333333, "33.33333333333333"),
        (math.nan, "NaN"),
        (0.0, "0.0"),
        (-10.0, "-10.0"),
        (100.0, "100.0"),
        (0.001, "0.001"),
        (0.0001, "1.0E-4"),
        (1e-5, "1.0E-5"),
        (1234567.0, "1234567.0"),
        (1e7, "1.0E7"),
        (12345678.0, "1.2345678E7"),
        (5, "5"),
        (0, "0"),
        ("No Hit", "No Hit"),
        ("10-14", "10-14"),
    ],
)
def test_format_value(value, text) -> None:
    assert format_value(value) == text


def basic() -> ModuleResult:
    return ModuleResult(
        "Basic Statistics",
        "pass",
        ["Measure", "Value"],
        pl.DataFrame({"Measure": ["Filename", "Total Sequences"], "Value": ["x.fq", "3"]}),
    )


def dup() -> ModuleResult:
    return ModuleResult(
        "Sequence Duplication Levels",
        "fail",
        ["Duplication Level", "Percentage of total"],
        pl.DataFrame({"Duplication Level": ["1", "2"], "Percentage of total": [0.0, 100.0]}),
        extra={"Total Deduplicated Percentage": 33.33333333333333},
    )


def empty_overrep() -> ModuleResult:
    cols = ["Sequence", "Count", "Percentage", "Possible Source"]
    schema = {
        "Sequence": pl.String,
        "Count": pl.Int64,
        "Percentage": pl.Float64,
        "Possible Source": pl.String,
    }
    return ModuleResult("Overrepresented sequences", "pass", cols, pl.DataFrame(schema=schema))


EXPECTED = (
    "##FastQC\t0.12.1\n"
    ">>Basic Statistics\tpass\n"
    "#Measure\tValue\n"
    "Filename\tx.fq\n"
    "Total Sequences\t3\n"
    ">>END_MODULE\n"
    ">>Sequence Duplication Levels\tfail\n"
    "#Total Deduplicated Percentage\t33.33333333333333\n"
    "#Duplication Level\tPercentage of total\n"
    "1\t0.0\n"
    "2\t100.0\n"
    ">>END_MODULE\n"
    ">>Overrepresented sequences\tpass\n"
    ">>END_MODULE\n"
)


def test_render_exact() -> None:
    assert FASTQC_COMPAT_VERSION == "0.12.1"
    assert render_fastqc_data([basic(), dup(), empty_overrep()]) == EXPECTED


def test_render_version_argument() -> None:
    assert render_fastqc_data([basic()], version="9.9.9").startswith("##FastQC\t9.9.9\n")


def test_render_nan_and_ints() -> None:
    m = ModuleResult(
        "Per sequence quality scores",
        "pass",
        ["Quality", "Count"],
        pl.DataFrame({"Quality": [2, 3], "Count": [1.0, math.nan]}),
    )
    assert "\n2\t1.0\n3\tNaN\n" in render_fastqc_data([m])


def test_render_round_trips_through_parser() -> None:
    rep = parse_fastqc_data(render_fastqc_data([basic(), dup(), empty_overrep()]))
    assert list(rep.modules) == [
        "Basic Statistics",
        "Sequence Duplication Levels",
        "Overrepresented sequences",
    ]
    assert rep.modules["Sequence Duplication Levels"].extras == {
        "Total Deduplicated Percentage": "33.33333333333333"
    }


def test_render_summary_exact() -> None:
    text = render_summary([basic(), dup(), empty_overrep()], "x.fq")
    assert text == (
        "PASS\tBasic Statistics\tx.fq\n"
        "FAIL\tSequence Duplication Levels\tx.fq\n"
        "PASS\tOverrepresented sequences\tx.fq\n"
    )


def _golden_stems() -> list[str]:
    from conftest import GOLDEN_DIR

    return sorted(d.name for d in GOLDEN_DIR.iterdir() if d.is_dir())


@pytest.mark.parametrize("stem", _golden_stems())
def test_reproduces_golden_files_byte_for_byte(stem) -> None:
    """With the original strings as cells, rendering gives back FastQC's exact files."""
    from conftest import GOLDEN_DIR

    text = (GOLDEN_DIR / stem / "fastqc_data.txt").read_text()
    results = results_from_report(parse_fastqc_data(text), as_strings=True)
    assert render_fastqc_data(results) == text
    filename = parse_fastqc_data(text).basic("Filename")
    assert render_summary(results, filename) == (GOLDEN_DIR / stem / "summary.txt").read_text()
