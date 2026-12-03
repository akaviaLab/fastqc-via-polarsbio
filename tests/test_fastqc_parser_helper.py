"""Tests for the test helper ``helpers.fastqc_parser`` (pass without our code)."""

from __future__ import annotations

import pytest

from helpers.fastqc_parser import compare_modules, parse_fastqc_data

SAMPLE = (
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
    "3\t100.0\n"
    ">>END_MODULE\n"
    ">>Overrepresented sequences\tpass\n"
    ">>END_MODULE\n"
)


def test_parse_structure() -> None:
    rep = parse_fastqc_data(SAMPLE)
    assert rep.version == "0.12.1"
    assert list(rep.modules) == [
        "Basic Statistics",
        "Sequence Duplication Levels",
        "Overrepresented sequences",
    ]
    dup = rep.modules["Sequence Duplication Levels"]
    assert dup.status == "fail"
    assert dup.extras == {"Total Deduplicated Percentage": "33.33333333333333"}
    assert dup.columns == ["Duplication Level", "Percentage of total"]
    assert dup.rows == [["1", "0.0"], ["3", "100.0"]]
    over = rep.modules["Overrepresented sequences"]
    assert over.columns == [] and over.rows == []
    assert rep.basic("Total Sequences") == "3"


@pytest.mark.parametrize(
    "bad",
    ["", ">>Basic Statistics\tpass\n>>END_MODULE\n", "##FastQC\t0.12.1\n>>A\tpass\n#x\n1\n"],
)
def test_parse_rejects_malformed(bad) -> None:
    with pytest.raises(ValueError):
        parse_fastqc_data(bad)


def test_parse_all_goldens(golden) -> None:
    from conftest import GOLDEN_DIR

    stems = [d.name for d in GOLDEN_DIR.iterdir() if d.is_dir()]
    assert stems
    for stem in stems:
        rep = golden(stem)
        assert "Basic Statistics" in rep.modules
        assert rep.basic("File type") == "Conventional base calls"


def test_compare_identical_and_tolerances() -> None:
    a = parse_fastqc_data(SAMPLE)
    assert compare_modules(a, parse_fastqc_data(SAMPLE)) == []
    # duplication tolerance is 5.0
    near = parse_fastqc_data(SAMPLE.replace("3\t100.0", "3\t96.0"))
    assert compare_modules(near, a) == []
    far = parse_fastqc_data(SAMPLE.replace("3\t100.0", "3\t90.0"))
    assert any("Percentage of total" in d for d in compare_modules(far, a))


def test_compare_reports_status_label_and_exact_mismatches() -> None:
    a = parse_fastqc_data(SAMPLE)
    status = parse_fastqc_data(SAMPLE.replace("Levels\tfail", "Levels\twarn"))
    assert any("status" in d for d in compare_modules(status, a))
    label = parse_fastqc_data(SAMPLE.replace("\n3\t100.0", "\n4\t100.0"))
    assert any("label" in d for d in compare_modules(label, a))
    basic = parse_fastqc_data(SAMPLE.replace("Total Sequences\t3", "Total Sequences\t4"))
    assert compare_modules(basic, a)  # Basic Statistics is exact
    renamed = parse_fastqc_data(SAMPLE.replace("x.fq", "y.fq"))
    assert compare_modules(renamed, a, ignore_basic=frozenset({"Filename"})) == []


def test_compare_nan_matches_nan_only() -> None:
    text = (
        "##FastQC\t0.12.1\n>>Per base sequence quality\tpass\n#Base\tMean\tMedian\n"
        "1\t30.0\tNaN\n>>END_MODULE\n"
    )
    a = parse_fastqc_data(text)
    assert compare_modules(parse_fastqc_data(text), a) == []
    b = parse_fastqc_data(text.replace("NaN", "30.0"))
    assert compare_modules(b, a)
