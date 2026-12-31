"""Run one QC module on in-memory reads (via the reference ``Tables`` builder)."""

from __future__ import annotations

from pathlib import Path
from types import ModuleType

from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult
from helpers.fastq import Read, phred
from helpers.reference import default_limits, parse_named, reference_tables


def run_module_or_none(
    module: ModuleType,
    reads: list[Read],
    *,
    cfg: Config | None = None,
    limits: Limits | None = None,
    filename: str = "test.fastq",
) -> ModuleResult | None:
    """``module.compute`` on reference tables built from ``reads``; may return ``None``.

    Use this only to test that a module is omitted (Per tile sequence quality, Per base
    sequence quality, Per sequence quality scores); otherwise use :func:`run_module`.

    Parameters
    ----------
    module : ModuleType
        A ``fastqc_pb.modules.*`` module.
    reads : list of Read
        Input reads.
    cfg : Config, optional
        ``None`` means ``Config()``. The tables are built with the adapters from
        ``cfg.adapters_path``.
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
    if limits is None:
        limits = default_limits()
    adapters = parse_named(Path(str(cfg.adapters_path)))
    tables = reference_tables(reads, cfg, adapters, filename)
    return module.compute(tables, cfg, limits)


def run_module(
    module: ModuleType,
    reads: list[Read],
    *,
    cfg: Config | None = None,
    limits: Limits | None = None,
    filename: str = "test.fastq",
) -> ModuleResult:
    """Like :func:`run_module_or_none`, but fail the test if ``compute`` returns ``None``.

    Returns
    -------
    result : ModuleResult
        What ``compute`` returned.
    """
    result = run_module_or_none(module, reads, cfg=cfg, limits=limits, filename=filename)
    assert result is not None, f"{module.__name__}.compute returned None"
    return result


def get_rows(result: ModuleResult) -> list[tuple]:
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
