"""report/html.py: self-contained HTML report."""

from __future__ import annotations

import re

import pytest

from fastqc_pb.report.html import render_html
from fastqc_pb.types import ModuleResult
from helpers.golden_results import results_from_report

NFCORE_ROW = "<tr><td>File type</td><td>Conventional base calls</td></tr>"


@pytest.fixture(scope="module", params=["illumina_tiles", "uniform_q30", "overrepresented"])
def report(request) -> tuple[list[ModuleResult], str]:
    from conftest import load_golden

    results = results_from_report(load_golden(request.param))
    return results, render_html(results, f"{request.param}.fastq")


def test_is_html_document(report) -> None:
    _, html = report
    assert re.match(r"\s*<!doctype html", html, re.I)
    assert "</html>" in html.lower()


def test_self_contained(report) -> None:
    _, html = report
    # every src=/href= is a local anchor or inline data
    for attr in re.findall(r"""(?:src|href)\s*=\s*["']([^"']*)["']""", html, re.I):
        assert attr.startswith(("#", "data:")), attr
    assert not re.search(r"<link\b[^>]*rel=[\"']?stylesheet", html, re.I)
    assert not re.search(r"<script\b[^>]*\bsrc=", html, re.I)
    assert "url(http" not in html


def test_nfcore_file_type_row(report) -> None:
    assert NFCORE_ROW in report[1]


def test_section_per_module_with_status(report) -> None:
    results, html = report
    for i, r in enumerate(results):
        m = re.search(rf'<section[^>]*id="M{i}"[^>]*>(.*?)</section>', html, re.S)
        assert m, f"section M{i} missing"
        section_and_tag = m.group(0)
        assert r.name in section_and_tag
        assert f"status-{r.status}" in section_and_tag
        assert f'href="#M{i}"' in html


def test_plots(report) -> None:
    results, html = report
    plots = len(re.findall(r"<svg\b", html)) + html.count("data:image/png;base64,")
    plotted = [
        r for r in results if r.name not in ("Basic Statistics", "Overrepresented sequences")
    ]
    assert plots >= len(plotted)


def test_filename_shown_and_escaped() -> None:
    from conftest import load_golden

    results = results_from_report(load_golden("uniform_q30"))
    html = render_html(results, "a<b>&c.fastq")
    assert "a&lt;b&gt;&amp;c.fastq" in html
    assert "<b>&c" not in html
