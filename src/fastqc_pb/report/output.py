"""Writing results to disk with FastQC's names and zip layout."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from fastqc_pb.types import ModuleResult


@dataclass(frozen=True)
class OutputPaths:
    """Where :func:`write_outputs` put its files.

    Attributes
    ----------
    html : Path
        ``{outdir}/{stem}_fastqc.html``.
    zip : Path
        ``{outdir}/{stem}_fastqc.zip``.
    data_dir : str
        Name of the folder inside the zip: ``"{stem}_fastqc"``.
    """

    html: Path
    zip: Path
    data_dir: str


def output_stem(path: str | Path) -> str:
    """FastQC's base name for the output files.

    Drop the directory, then strip each of these suffixes **once, in this order**, only
    when at the end (case-sensitive): ``.gz``, ``.bz2``, ``.txt``, ``.fastq``, ``.fq``,
    ``.csfastq``, ``.sam``, ``.bam``, ``.ubam``.

    Checked against FastQC 0.12.1: ``x.fastq.gz`` -> ``x``, ``y.fq.txt.gz`` -> ``y``,
    ``w.gz.fastq`` -> ``w.gz`` (``.gz`` was checked before ``.fastq`` was removed),
    ``z.fastq.bgz`` -> ``z.fastq.bgz`` (FastQC itself can't read .bgz; we can).

    Parameters
    ----------
    path : str or Path
        Input file.

    Returns
    -------
    stem : str
        The base name, e.g. ``"x"`` (outputs are ``{stem}_fastqc.html`` / ``.zip``).
    """
    raise NotImplementedError


def write_outputs(
    results: list[ModuleResult], path: str | Path, outdir: str | Path, version: str | None = None
) -> OutputPaths:
    """Write ``{stem}_fastqc.html`` and ``{stem}_fastqc.zip`` into ``outdir``.

    The zip contains, under a folder ``{stem}_fastqc/``: ``fastqc_data.txt``,
    ``summary.txt`` and ``fastqc_report.html``. Existing outputs are overwritten.

    Parameters
    ----------
    results : list of ModuleResult
        Module results in output order.
    path : str or Path
        The input file; its name gives the stem and the ``summary.txt`` filename.
    outdir : str or Path
        Output directory (created if needed).
    version : str, optional
        Written after ``##FastQC``; ``None`` means ``FASTQC_COMPAT_VERSION``.

    Returns
    -------
    paths : OutputPaths
        Where the HTML and zip were written, and the folder name inside the zip.
    """
    raise NotImplementedError
