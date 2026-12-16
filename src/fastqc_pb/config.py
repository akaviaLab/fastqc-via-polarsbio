"""Run configuration (mirrors the FastQC command-line options we support)."""

from __future__ import annotations

from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path
from typing import TYPE_CHECKING, Literal

if TYPE_CHECKING:
    from importlib.resources.abc import Traversable

Format = Literal["auto", "fastq", "bam"]

DEFAULT_ADAPTERS_FILE = files("fastqc_pb") / "data" / "adapters.tsv"
DEFAULT_CONTAMINANTS_FILE = files("fastqc_pb") / "data" / "contaminants.tsv"


@dataclass
class Config:
    """Options for one fastqc-pb run.

    Attributes
    ----------
    nogroup : bool, default False
        Disable base grouping for reads >50bp (FastQC ``--nogroup``).
    threads : int, optional
        Number of threads for polars / polars-bio. ``None`` = library default.
    adapters_path : Path or Traversable, default DEFAULT_ADAPTERS_FILE
        Adapter list (FastQC ``--adapters`` format: ``name<TAB>seq``). Defaults to the
        bundled copy of FastQC's list, :data:`DEFAULT_ADAPTERS_FILE`.
    contaminants_path : Path or Traversable, default DEFAULT_CONTAMINANTS_FILE
        Contaminant list (FastQC ``--contaminants`` format). Defaults to the bundled copy
        of FastQC's list, :data:`DEFAULT_CONTAMINANTS_FILE`.
    limits_path : Path, optional
        Custom limits file (FastQC ``--limits`` format).
    dup_unique_limit : int, default 100_000
        How many distinct sequences the duplication module tracks
        before it stops adding new ones (FastQC uses 100,000). Must be at least 1.
    fmt : {"auto", "fastq", "bam"}, default "auto"
        Input format; ``"auto"`` detects from the file extension.

    Raises
    ------
    ValueError
        ``dup_unique_limit`` is less than 1.
    """

    nogroup: bool = False
    threads: int | None = None
    adapters_path: Path | Traversable = DEFAULT_ADAPTERS_FILE
    contaminants_path: Path | Traversable = DEFAULT_CONTAMINANTS_FILE
    limits_path: Path | None = None
    dup_unique_limit: int = 100_000
    fmt: Format = "auto"

    def __post_init__(self) -> None:
        """Validate the options."""
        if self.dup_unique_limit < 1:
            msg = f"dup_unique_limit must be at least 1, got {self.dup_unique_limit}"
            raise ValueError(msg)
