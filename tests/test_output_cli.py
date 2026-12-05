"""report/output.py and cli.py."""

from __future__ import annotations

import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

import fastqc_pb
from fastqc_pb.cli import main
from fastqc_pb.report.fastqc_text import render_fastqc_data, render_summary
from fastqc_pb.report.output import OutputPaths, output_stem, write_outputs
from fastqc_pb.types import ModuleResult
from helpers.fastqc_parser import parse_fastqc_data
from helpers.golden_results import results_from_report

NFCORE_ROW = "<tr><td>File type</td><td>Conventional base calls</td></tr>"


@pytest.mark.parametrize(
    ("name", "stem"),
    [
        ("x.fastq.gz", "x"),
        ("y.fq.txt.gz", "y"),
        ("w.gz.fastq", "w.gz"),
        ("z.fastq.bgz", "z.fastq.bgz"),
        ("a.fq.bz2", "a"),
        ("sample.fastq", "sample"),
        ("my.sample.fq.gz", "my.sample"),
        ("dir/sub/s.bam", "s"),
        ("r.ubam", "r"),
        ("x.sam", "x"),
        ("x.csfastq", "x"),
        ("x.txt", "x"),
        ("test.paired_end.sorted.bam", "test.paired_end.sorted"),
    ],
)
def test_output_stem(name, stem) -> None:
    assert output_stem(name) == stem
    assert output_stem(Path(name)) == stem


# ---------------------------------------------------------------- write_outputs
@pytest.fixture
def results() -> list[ModuleResult]:
    from conftest import load_golden

    return results_from_report(load_golden("illumina_tiles"))


def test_write_outputs_layout(results, tmp_path) -> None:
    out = tmp_path / "new" / "dir"
    paths = write_outputs(results, "data/illumina_tiles.fastq", out)
    assert isinstance(paths, OutputPaths)
    assert paths.html == out / "illumina_tiles_fastqc.html"
    assert paths.zip == out / "illumina_tiles_fastqc.zip"
    assert paths.data_dir == "illumina_tiles_fastqc"
    assert paths.html.is_file() and paths.zip.is_file()
    with zipfile.ZipFile(paths.zip) as z:
        files = {n for n in z.namelist() if not n.endswith("/")}
        assert files == {
            "illumina_tiles_fastqc/fastqc_data.txt",
            "illumina_tiles_fastqc/summary.txt",
            "illumina_tiles_fastqc/fastqc_report.html",
        }
        assert z.read("illumina_tiles_fastqc/fastqc_data.txt").decode() == render_fastqc_data(
            results
        )
        assert z.read("illumina_tiles_fastqc/summary.txt").decode() == render_summary(
            results, "illumina_tiles.fastq"
        )
        assert z.read("illumina_tiles_fastqc/fastqc_report.html").decode() == paths.html.read_text()
    assert NFCORE_ROW in paths.html.read_text()


def test_write_outputs_version(results, tmp_path) -> None:
    paths = write_outputs(results, "x.fastq", tmp_path, version="1.2.3")
    with zipfile.ZipFile(paths.zip) as z:
        assert z.read("x_fastqc/fastqc_data.txt").decode().startswith("##FastQC\t1.2.3\n")


def test_write_outputs_overwrites(results, tmp_path) -> None:
    write_outputs(results, "x.fastq", tmp_path)
    results[0].status = "warn"
    paths = write_outputs(results, "x.fastq", tmp_path)
    with zipfile.ZipFile(paths.zip) as z:
        assert z.read("x_fastqc/summary.txt").decode().startswith("WARN\tBasic Statistics")


# ---------------------------------------------------------------- cli
@pytest.fixture
def inputs(synthetic_dir, tmp_path) -> Path:
    d = tmp_path / "in"
    d.mkdir()
    for name in (
        "uniform_q30.fastq",
        "illumina_tiles.fastq",
        "long_reads_200bp.fastq",
        "reads_bam.bam",
    ):
        shutil.copy(synthetic_dir / name, d / name)
    return d


def read_data(zip_path: Path) -> str:
    with zipfile.ZipFile(zip_path) as z:
        name = next(n for n in z.namelist() if n.endswith("/fastqc_data.txt"))
        return z.read(name).decode()


def test_single_file(inputs, tmp_path) -> None:
    out = tmp_path / "out"
    out.mkdir()
    assert main([str(inputs / "uniform_q30.fastq"), "-o", str(out)]) == 0
    assert (out / "uniform_q30_fastqc.html").is_file()
    rep = parse_fastqc_data(read_data(out / "uniform_q30_fastqc.zip"))
    assert rep.basic("Total Sequences") == "150"
    assert rep.basic("Filename") == "uniform_q30.fastq"


def test_default_outdir_is_input_dir(inputs) -> None:
    assert main([str(inputs / "uniform_q30.fastq")]) == 0
    assert (inputs / "uniform_q30_fastqc.zip").is_file()


def test_multiple_files_and_bam(inputs, tmp_path) -> None:
    out = tmp_path / "out"
    out.mkdir()
    files = [
        str(inputs / n) for n in ("uniform_q30.fastq", "illumina_tiles.fastq", "reads_bam.bam")
    ]
    assert main([*files, "--outdir", str(out)]) == 0
    for stem in ("uniform_q30", "illumina_tiles", "reads_bam"):
        assert (out / f"{stem}_fastqc.html").is_file()
        assert (out / f"{stem}_fastqc.zip").is_file()


def test_missing_file_others_still_processed(inputs, tmp_path, capsys) -> None:
    out = tmp_path / "out"
    out.mkdir()
    rc = main([str(inputs / "nope.fastq"), str(inputs / "uniform_q30.fastq"), "-o", str(out)])
    assert rc == 1
    assert "nope.fastq" in capsys.readouterr().err
    assert (out / "uniform_q30_fastqc.zip").is_file()


def test_bad_content_nonzero(tmp_path, capsys) -> None:
    bad = tmp_path / "bad.fastq"
    bad.write_text("this is not fastq\n")
    assert main([str(bad), "-o", str(tmp_path)]) == 1
    assert "bad.fastq" in capsys.readouterr().err


def test_missing_outdir_is_error(inputs, tmp_path) -> None:
    assert main([str(inputs / "uniform_q30.fastq"), "-o", str(tmp_path / "missing")]) == 1


def test_usage_error_exits_2() -> None:
    with pytest.raises(SystemExit) as exc:
        main([])
    assert exc.value.code == 2


def test_version(capsys) -> None:
    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert fastqc_pb.__version__ in capsys.readouterr().out


def test_nogroup(inputs, tmp_path, golden) -> None:
    out = tmp_path / "out"
    out.mkdir()
    long = str(inputs / "long_reads_200bp.fastq")
    assert main([long, "-o", str(out)]) == 0
    grouped = parse_fastqc_data(read_data(out / "long_reads_200bp_fastqc.zip"))
    n_bins = len(golden("long_reads_200bp").modules["Per base sequence quality"].rows)
    assert len(grouped.modules["Per base sequence quality"].rows) == n_bins
    assert main([long, "-o", str(out), "--nogroup"]) == 0
    ungrouped = parse_fastqc_data(read_data(out / "long_reads_200bp_fastqc.zip"))
    assert len(ungrouped.modules["Per base sequence quality"].rows) == 200


def test_format_option(inputs, tmp_path) -> None:
    odd = tmp_path / "reads.txt"
    shutil.copy(inputs / "uniform_q30.fastq", odd)
    assert main([str(odd), "-o", str(tmp_path)]) == 1  # cannot auto-detect .txt
    assert main([str(odd), "-o", str(tmp_path), "-f", "fastq"]) == 0
    assert (tmp_path / "reads_fastqc.zip").is_file()


def test_adapters_option(inputs, tmp_path) -> None:
    ad = tmp_path / "ad.txt"
    ad.write_text("OnlyOne\tACGTACGTACGT\n")
    assert (
        main([str(inputs / "uniform_q30.fastq"), "-o", str(tmp_path), "--adapters", str(ad)]) == 0
    )
    rep = parse_fastqc_data(read_data(tmp_path / "uniform_q30_fastqc.zip"))
    assert rep.modules["Adapter Content"].columns == ["Position", "OnlyOne"]


def test_limits_option(inputs, tmp_path) -> None:
    lim = tmp_path / "limits.txt"
    lim.write_text("duplication\twarn\t101\nadapter\tignore\t1\n")
    assert main([str(inputs / "uniform_q30.fastq"), "-o", str(tmp_path), "--limits", str(lim)]) == 0
    rep = parse_fastqc_data(read_data(tmp_path / "uniform_q30_fastqc.zip"))
    assert rep.modules["Sequence Duplication Levels"].status == "warn"
    assert "Adapter Content" not in rep.modules


def test_contaminants_option(synthetic_dir, tmp_path) -> None:
    from helpers.fastq import read_fastq

    hot = max(
        set(r.seq for r in read_fastq(synthetic_dir / "overrepresented.fastq")),
        key=[r.seq for r in read_fastq(synthetic_dir / "overrepresented.fastq")].count,
    )
    c = tmp_path / "cont.txt"
    c.write_text(f"Spike\t{hot}\n")
    src = synthetic_dir / "overrepresented.fastq"
    assert main([str(src), "-o", str(tmp_path), "--contaminants", str(c)]) == 0
    rows = (
        parse_fastqc_data(read_data(tmp_path / "overrepresented_fastqc.zip"))
        .modules["Overrepresented sequences"]
        .rows
    )
    assert rows[0][3] == "Spike (100% over 50bp)"


def test_threads_option(inputs, tmp_path) -> None:
    assert main([str(inputs / "uniform_q30.fastq"), "-o", str(tmp_path), "-t", "2"]) == 0


def test_console_script(inputs, tmp_path) -> None:
    exe = Path(sys.executable).with_name("fastqc-pb")
    if not exe.exists():
        pytest.skip("console script not installed (pip install -e .)")
    assert subprocess.run([str(exe), "--help"], capture_output=True).returncode == 0  # noqa: S603
    res = subprocess.run(  # noqa: S603
        [str(exe), str(inputs / "uniform_q30.fastq"), "-o", str(tmp_path)],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr
    assert (tmp_path / "uniform_q30_fastqc.html").is_file()
