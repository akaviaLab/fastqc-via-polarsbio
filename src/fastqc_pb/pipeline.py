"""One file in, module results out."""

from __future__ import annotations

from pathlib import Path

from fastqc_pb.config import Config
from fastqc_pb.types import ModuleResult


def run(path: str | Path, cfg: Config | None = None) -> list[ModuleResult]:
    """Run the whole QC pipeline on one file.

    ``scan_reads`` -> ``compute_tables`` (with ``load_adapters(cfg.adapters_path)``) ->
    ``run_all`` (with ``load_limits(cfg.limits_path)``). ``cfg`` defaults to ``Config()``.
    ``cfg.threads`` sets the polars / polars-bio thread count when given.
    """
    raise NotImplementedError
