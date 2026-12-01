"""Run configuration (mirrors the FastQC command-line options we support)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Literal

Format = Literal["auto", "fastq", "bam"]


@dataclass
class Config:
    """Options for one fastqc-pb run.

    Attributes
    ----------
    nogroup : bool, default False
        Disable base grouping for reads >50bp (FastQC ``--nogroup``).
    threads : int, optional
        Number of threads for polars / polars-bio. ``None`` = library default.
    adapters_path : Path, optional
        Custom adapter list (FastQC ``--adapters`` format: ``name<TAB>seq``).
    contaminants_path : Path, optional
        Custom contaminant list (FastQC ``--contaminants`` format).
    limits_path : Path, optional
        Custom limits file (FastQC ``--limits`` format).
    dup_unique_limit : int, default 100_000
        How many distinct sequences the duplication module tracks
        before it stops adding new ones (FastQC uses 100,000).
    fmt : {"auto", "fastq", "bam"}, default "auto"
        Input format; ``"auto"`` detects from the file extension.
    """

    nogroup: bool = False
    threads: int | None = None
    adapters_path: Path | None = None
    contaminants_path: Path | None = None
    limits_path: Path | None = None
    dup_unique_limit: int = 100_000
    fmt: Format = "auto"
