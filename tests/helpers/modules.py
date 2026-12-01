"""Run one QC module on in-memory reads (via the reference ``Tables`` builder)."""

from __future__ import annotations

from pathlib import Path
from types import ModuleType

from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult
from helpers.fastq import Read, phred
from helpers.reference import default_limits, parse_named, reference_tables


def run_module(
    module: ModuleType,
    reads: list[Read],
    *,
    cfg: Config | None = None,
    limits: Limits | None = None,
    filename: str = "test.fastq",
) -> ModuleResult | None:
    """``module.compute`` on reference tables built from ``reads``.

    Parameters
    ----------
    module : ModuleType
        A ``fastqc_pb.modules.*`` module.
    reads : list of Read
        Input reads.
    cfg : Config, optional
        ``None`` means ``Config()``. If ``cfg.adapters_path`` is set, the tables are built
        with those adapters too.
    limits : Limits, optional
        ``None`` means a fresh copy of the defaults.
    filename : str, default "test.fastq"
        ``Tables.filename``.

    Returns
    -------
    result : ModuleResult or None
        What ``compute`` returned.
    """
    cfg = cfg or Config()
    adapters = parse_named(Path(cfg.adapters_path)) if cfg.adapters_path else None
    tables = reference_tables(reads, cfg, adapters, filename)
    return module.compute(tables, cfg, limits if limits is not None else default_limits())


def rows(result: ModuleResult) -> list[tuple]:
    """The result table as a list of row tuples."""
    return result.table.rows()


def same(seq: str, q: int | list[int], n: int, prefix: str = "r") -> list[Read]:
    """``n`` copies of one read (quality: one Phred score for every base, or a list).

    Parameters
    ----------
    seq : str
        Sequence.
    q : int or list of int
        Phred score(s).
    n : int
        Number of reads.
    prefix : str, default "r"
        Read-name prefix.

    Returns
    -------
    reads : list of Read
        The reads.
    """
    qual = phred(q, len(seq)) if isinstance(q, int) else phred(q)
    return [Read(f"{prefix}{i}", seq, qual) for i in range(n)]
