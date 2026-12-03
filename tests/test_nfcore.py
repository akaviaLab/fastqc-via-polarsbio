"""Mirror of the nf-core/modules ``fastqc`` test cases (marker ``nfcore``).

Each case runs the CLI like the module does, then checks the outputs exist, the HTML has
the row nf-core greps for, and fastqc_data.txt matches the FastQC golden.
"""

from __future__ import annotations

import shutil
import zipfile
from pathlib import Path

import pytest

from fastqc_pb.cli import main
from helpers.fastqc_parser import compare_modules, parse_fastqc_data

pytestmark = pytest.mark.nfcore

NFCORE_ROW = "<tr><td>File type</td><td>Conventional base calls</td></tr>"


def run_case(nfcore_dir, tmp_path, files) -> Path:
    out = tmp_path / "out"
    out.mkdir()
    assert main([str(nfcore_dir / f) for f in files] + ["-o", str(out)]) == 0
    return out


def check_outputs(out, stem, golden, golden_stem=None) -> None:
    html = out / f"{stem}_fastqc.html"
    zp = out / f"{stem}_fastqc.zip"
    assert html.is_file() and zp.is_file()
    assert NFCORE_ROW in html.read_text()
    with zipfile.ZipFile(zp) as z:
        data = z.read(f"{stem}_fastqc/fastqc_data.txt").decode()
    ignore = frozenset({"Filename"}) if golden_stem else frozenset()
    diffs = compare_modules(
        parse_fastqc_data(data), golden(golden_stem or stem), ignore_basic=ignore
    )
    assert not diffs, "\n".join(diffs)


def test_single_end(nfcore_dir, tmp_path, golden) -> None:
    out = run_case(nfcore_dir, tmp_path, ["test_1.fastq.gz"])
    check_outputs(out, "test_1", golden)


def test_paired_end(nfcore_dir, tmp_path, golden) -> None:
    out = run_case(nfcore_dir, tmp_path, ["test_1.fastq.gz", "test_2.fastq.gz"])
    for stem in ("test_1", "test_2"):
        check_outputs(out, stem, golden)


def test_interleaved(nfcore_dir, tmp_path, golden) -> None:
    out = run_case(nfcore_dir, tmp_path, ["test_interleaved.fastq.gz"])
    check_outputs(out, "test_interleaved", golden)


def test_bam(nfcore_dir, tmp_path, golden) -> None:
    out = run_case(nfcore_dir, tmp_path, ["test.paired_end.sorted.bam"])
    check_outputs(out, "test.paired_end.sorted", golden)


def test_multiple(nfcore_dir, tmp_path, golden) -> None:
    files = ["test_1.fastq.gz", "test_2.fastq.gz", "test2_1.fastq.gz", "test2_2.fastq.gz"]
    out = run_case(nfcore_dir, tmp_path, files)
    assert len(list(out.glob("*_fastqc.html"))) == 4
    for f in files:
        check_outputs(out, f.removesuffix(".fastq.gz"), golden)


def test_custom_prefix(nfcore_dir, tmp_path, golden) -> None:
    # nf-core renames the input to "<prefix>.fastq.gz" before running FastQC
    renamed = tmp_path / "mysample.fastq.gz"
    shutil.copy(nfcore_dir / "test_1.fastq.gz", renamed)
    out = tmp_path / "out"
    out.mkdir()
    assert main([str(renamed), "-o", str(out)]) == 0
    check_outputs(out, "mysample", golden, golden_stem="test_1")
