"""One file in, module results out."""

from __future__ import annotations

from pathlib import Path

from fastqc_pb.config import Config
from fastqc_pb.types import ModuleResult


def run(path: str | Path, cfg: Config | None = None) -> list[ModuleResult]:
    """Run the whole QC pipeline on one file.

    ``scan_reads`` -> ``compute_tables``
    (with ``read_named_sequences(cfg.adapters_path or DEFAULT_ADAPTERS_FILE)``) ->
    ``run_all`` (with ``load_limits(cfg.limits_path)``). ``cfg.threads`` sets the
    polars / polars-bio thread count when given.

    Parameters
    ----------
    path : str or Path
        Input FASTQ or BAM file.
    cfg : Config, optional
        Run options; ``None`` means ``Config()``.

    Returns
    -------
    results : list of ModuleResult
        One :class:`ModuleResult` per reported module, in FastQC order.

    Raises
    ------
    FileNotFoundError
        ``path`` does not exist.
    ValueError
        Unknown format or unreadable content.
    """
    raise NotImplementedError
