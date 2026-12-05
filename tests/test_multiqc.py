"""MultiQC reads our output exactly as it reads FastQC's (markers ``multiqc``, ``slow``).

MultiQC runs once on FastQC's golden outputs and once on ours for the same inputs. Both
runs must produce the same data files, the same samples and the same per-sample fields.
"""

from __future__ import annotations

import csv
import shutil
import subprocess

import pytest

from fastqc_pb.cli import main
from helpers.synthetic import FILES

pytestmark = [pytest.mark.multiqc, pytest.mark.slow]

INPUTS = [
    "uniform_q30.fastq",
    "illumina_tiles.fastq",
    "overrepresented.fastq",
    "reads_bam.bam",
    "adapter_tail.fastq",
]


def run_multiqc(exe, src, out) -> tuple[dict[str, dict[str, str]], set[str]]:
    res = subprocess.run(  # noqa: S603
        [exe, "-q", "-f", "--no-ai", "-o", str(out), str(src)], capture_output=True, text=True
    )
    if res.returncode != 0 and "--no-ai" in res.stderr:
        res = subprocess.run(  # noqa: S603
            [exe, "-q", "-f", "-o", str(out), str(src)], capture_output=True, text=True
        )
    assert res.returncode == 0, res.stderr
    data = out / "multiqc_data"
    with open(data / "multiqc_fastqc.txt", newline="") as fh:
        rows = {r["Sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
    files = {p.name for p in data.glob("fastqc*.txt")}
    return rows, files


@pytest.fixture(scope="module")
def runs(
    multiqc_exe, synthetic_dir, tmp_path_factory
) -> tuple[tuple[dict[str, dict[str, str]], set[str]], tuple[dict[str, dict[str, str]], set[str]]]:
    from conftest import GOLDEN_DIR

    base = tmp_path_factory.mktemp("mqc")
    golden_in = base / "golden_in"
    for f in INPUTS:
        stem = f.split(".")[0]
        d = golden_in / f"{stem}_fastqc"
        d.mkdir(parents=True)
        shutil.copy(GOLDEN_DIR / stem / "fastqc_data.txt", d)
        shutil.copy(GOLDEN_DIR / stem / "summary.txt", d)
    ours_in = base / "ours_in"
    ours_in.mkdir()
    assert main([str(synthetic_dir / f) for f in INPUTS] + ["-o", str(ours_in)]) == 0
    return run_multiqc(multiqc_exe, golden_in, base / "golden_out"), run_multiqc(
        multiqc_exe, ours_in, base / "ours_out"
    )


def test_same_samples(runs) -> None:
    (g_rows, _), (o_rows, _) = runs
    assert set(o_rows) == set(g_rows) == {f.split(".")[0] for f in INPUTS}


def test_same_plot_data_files(runs) -> None:
    (_, g_files), (_, o_files) = runs
    assert o_files == g_files


def test_same_fields_and_statuses(runs) -> None:
    (g_rows, _), (o_rows, _) = runs
    for sample, g in g_rows.items():
        o = o_rows[sample]
        assert set(o) == set(g)
        for key in ("Total Sequences", "Encoding", "Sequence length", "%GC", "File type"):
            assert o[key] == g[key], (sample, key)
        statuses = [
            k for k in g if k.replace("_", " ").islower() and g[k] in ("pass", "warn", "fail")
        ]
        for key in statuses:
            assert o[key] == g[key], (sample, key)


def test_inputs_exist() -> None:
    assert all(f in FILES for f in INPUTS)
