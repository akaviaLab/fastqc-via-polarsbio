"""pipeline.run and modules.run_all."""

from __future__ import annotations

import pytest

from fastqc_pb.config import Config
from fastqc_pb.modules import MODULE_ORDER, run_all
from fastqc_pb.pipeline import run
from fastqc_pb.types import ModuleResult
from helpers.reference import default_limits, reference_tables
from helpers.synthetic import illumina_tiles, uniform_q30

ALL_NAMES = [name for name, _, _ in MODULE_ORDER]
NO_TILE = [n for n in ALL_NAMES if n != "Per tile sequence quality"]


def test_run_all_order_and_tile_skip() -> None:
    names = [r.name for r in run_all(reference_tables(uniform_q30()), Config(), default_limits())]
    assert names == NO_TILE
    names = [
        r.name for r in run_all(reference_tables(illumina_tiles()), Config(), default_limits())
    ]
    assert names == ALL_NAMES


def test_run_all_respects_ignore() -> None:
    lim = default_limits()
    lim["adapter"]["ignore"] = 1
    lim["duplication"]["ignore"] = 1
    names = [r.name for r in run_all(reference_tables(uniform_q30()), Config(), lim)]
    assert names == [
        n for n in NO_TILE if n not in ("Adapter Content", "Sequence Duplication Levels")
    ]


def test_run_returns_module_results(synthetic_dir, golden) -> None:
    results = run(synthetic_dir / "illumina_tiles.fastq")
    assert all(isinstance(r, ModuleResult) for r in results)
    assert [r.name for r in results] == list(golden("illumina_tiles").modules)


def test_run_default_config(synthetic_dir) -> None:
    assert [r.name for r in run(synthetic_dir / "uniform_q30.fastq")] == NO_TILE
    assert [r.name for r in run(str(synthetic_dir / "uniform_q30.fastq"), None)] == NO_TILE


def test_run_with_limits_file(synthetic_dir, tmp_path) -> None:
    p = tmp_path / "limits.txt"
    p.write_text("adapter\tignore\t1\nduplication\twarn\t101\n")
    results = {r.name: r for r in run(synthetic_dir / "uniform_q30.fastq", Config(limits_path=p))}
    assert "Adapter Content" not in results
    assert results["Sequence Duplication Levels"].status == "warn"  # 100% < 101


def test_run_nogroup(synthetic_dir) -> None:
    res = {r.name: r for r in run(synthetic_dir / "long_reads_200bp.fastq", Config(nogroup=True))}
    assert res["Per base sequence quality"].table.height == 200


def test_run_threads(synthetic_dir) -> None:
    assert run(synthetic_dir / "uniform_q30.fastq", Config(threads=1))


def test_run_bam(synthetic_dir) -> None:
    res = {r.name: r for r in run(synthetic_dir / "reads_bam.bam")}
    assert dict(res["Basic Statistics"].table.rows())["Total Sequences"] == "150"


def test_run_missing_file(tmp_path) -> None:
    with pytest.raises(FileNotFoundError):
        run(tmp_path / "missing.fastq")
