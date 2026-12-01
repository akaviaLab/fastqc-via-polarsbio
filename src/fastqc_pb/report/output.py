"""Writing results to disk with FastQC's names and zip layout."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from fastqc_pb.types import ModuleResult


@dataclass(frozen=True)
class OutputPaths:
    html: Path  # {outdir}/{stem}_fastqc.html
    zip: Path  # {outdir}/{stem}_fastqc.zip
    data_dir: str  # name of the folder inside the zip: "{stem}_fastqc"


def output_stem(path: str | Path) -> str:
    """FastQC's base name: drop the directory, then strip each of these suffixes **once,
    in this order**, only when at the end (case-sensitive): ``.gz``, ``.bz2``, ``.txt``,
    ``.fastq``, ``.fq``, ``.csfastq``, ``.sam``, ``.bam``, ``.ubam``.

    Checked against FastQC 0.12.1: ``x.fastq.gz`` -> ``x``, ``y.fq.txt.gz`` -> ``y``,
    ``w.gz.fastq`` -> ``w.gz`` (``.gz`` was checked before ``.fastq`` was removed),
    ``z.fastq.bgz`` -> ``z.fastq.bgz`` (FastQC itself can't read .bgz; we can).
    """
    raise NotImplementedError


def write_outputs(
    results: list[ModuleResult], path: str | Path, outdir: str | Path, version: str | None = None
) -> OutputPaths:
    """Write ``{stem}_fastqc.html`` and ``{stem}_fastqc.zip`` into ``outdir`` (created if needed).

    The zip contains, under a folder ``{stem}_fastqc/``:
    ``fastqc_data.txt``, ``summary.txt`` and ``fastqc_report.html``.
    Existing outputs are overwritten. ``path`` is the input file; its name is used for
    the stem and for ``summary.txt``.
    """
    raise NotImplementedError
