"""Shared fixtures.

* ``synthetic_dir`` / ``synthetic_file``: committed inputs in ``tests/data/synthetic/``.
* ``nfcore_dir``: nf-core test data, downloaded once into ``tests/data/nfcore/``;
  tests using it are skipped when offline.
* ``golden``: FastQC 0.12.1 outputs in ``tests/golden/<stem>/``.
* ``write_reads``: write reads to a temp FASTQ/BAM file.
"""

from __future__ import annotations

import importlib.util
import shutil
from collections.abc import Callable
from pathlib import Path
from types import ModuleType

import pytest

from fastqc_pb.limits import Limits
from helpers.fastq import Read, write_bam, write_fastq
from helpers.fastqc_parser import ParsedReport, parse_fastqc_data
from helpers.reference import default_limits

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent
SYNTHETIC_DIR = TESTS_DIR / "data" / "synthetic"
NFCORE_DIR = TESTS_DIR / "data" / "nfcore"
GOLDEN_DIR = TESTS_DIR / "golden"

#: nf-core inputs (file names inside NFCORE_DIR).
NFCORE_FILES = [
    "test_1.fastq.gz",
    "test_2.fastq.gz",
    "test2_1.fastq.gz",
    "test2_2.fastq.gz",
    "test_interleaved.fastq.gz",
    "test.paired_end.sorted.bam",
]


def _load_fetch_module() -> ModuleType:
    spec = importlib.util.spec_from_file_location(
        "fetch_nfcore_data", REPO_ROOT / "scripts" / "fetch_nfcore_data.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="session")
def synthetic_dir() -> Path:
    """Directory of committed synthetic inputs."""
    if not SYNTHETIC_DIR.is_dir():
        pytest.fail("tests/data/synthetic missing: run scripts/make_synthetic.py")
    return SYNTHETIC_DIR


@pytest.fixture(scope="session")
def nfcore_dir() -> Path:
    """nf-core test data directory; downloads missing files, skips the test if offline."""
    missing = [f for f in NFCORE_FILES if not (NFCORE_DIR / f).exists()]
    if missing:
        try:
            rc = _load_fetch_module().main(["--dest", str(NFCORE_DIR)])
        except Exception as exc:  # pragma: no cover - network dependent
            pytest.skip(f"nf-core test data unavailable: {exc}")
        if rc != 0:
            pytest.skip("nf-core test data unavailable (download failed)")
    return NFCORE_DIR


def load_golden(stem: str) -> ParsedReport:
    """Parse ``tests/golden/<stem>/fastqc_data.txt``.

    Parameters
    ----------
    stem : str
        Golden directory name.

    Returns
    -------
    report : ParsedReport
        The parsed FastQC output.
    """
    return parse_fastqc_data((GOLDEN_DIR / stem / "fastqc_data.txt").read_text())


@pytest.fixture
def golden() -> Callable[[str], ParsedReport]:
    """``golden(stem) -> ParsedReport`` for FastQC's output on that input."""
    return load_golden


@pytest.fixture
def write_reads(tmp_path) -> Callable[..., Path]:
    """Factory: ``write_reads(reads, name="reads.fastq", compress=None) -> Path``.

    ``name`` ending in ``.bam`` writes BAM (reads as stored, see ``helpers.fastq.write_bam``).
    ``compress`` is ``None``, ``"gzip"`` or ``"bgzf"`` for FASTQ.
    """

    def _write(reads: list[Read], name: str = "reads.fastq", compress: str | None = None) -> Path:
        path = tmp_path / name
        if name.endswith(".bam"):
            return write_bam(path, reads)
        return write_fastq(path, reads, compress=compress)

    return _write


@pytest.fixture
def limits() -> Limits:
    """A fresh, mutable copy of the default limits."""
    return default_limits()


@pytest.fixture(scope="session")
def multiqc_exe() -> str:
    """Path to ``multiqc``; skips when it is not installed."""
    import sys

    exe = Path(sys.executable).with_name("multiqc")
    found = str(exe) if exe.exists() else shutil.which("multiqc")
    if not found:
        pytest.skip("multiqc not installed")
    return found
