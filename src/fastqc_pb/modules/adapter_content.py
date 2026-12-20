"""Adapter Content."""

from __future__ import annotations

import polars as pl

from fastqc_pb.aggregate import Tables
from fastqc_pb.config import Config
from fastqc_pb.limits import Limits
from fastqc_pb.types import ModuleResult

NAME = "Adapter Content"


def schema(adapter_names: list[str]) -> pl.Schema:
    """Build the result table's schema for the given adapters.

    The columns are ``Position`` (a string, the :func:`~fastqc_pb.grouping.group_label` of the bin),
    then one float column per adapter, named after it, in list order.

    Parameters
    ----------
    adapter_names : list of str
        Adapter names in list order (the ``name`` column of
        ``read_named_sequences(cfg.adapters_path)``).

    Returns
    -------
    table_schema : polars.Schema
        Column names (FastQC header order) and dtypes of the result table.

    Raises
    ------
    polars.exceptions.DuplicateError
        If a name repeats, or an adapter is named ``Position``.
    """
    return pl.Schema([("Position", pl.String), *((name, pl.Float64) for name in adapter_names)])


def compute(tables: Tables, cfg: Config, limits: Limits) -> ModuleResult:
    """Compute the Adapter Content module.

    Cumulative % of reads containing each adapter at or before each position.

    Per position ``p`` and adapter: ``(reads with first_pos <= p) / total_reads * 100``. Adapters
    are counted independently (a read with two adapters adds to both columns), and a read counts at
    every ``p >= first_pos``, even past its own end (see
    :attr:`~fastqc_pb.aggregate.Tables.adapter_pos`). Positions run from ``1`` to
    ``max_length - longest_adapter_len + 1`` and are binned with
    :func:`~fastqc_pb.grouping.base_groups` of that span. A bin's value is the mean of its
    positions.

    Returns
    -------
    result : ModuleResult
        ``name=NAME``, table schema :func:`schema` of the adapter names, in list order
        (adapters from ``read_named_sequences(cfg.adapters_path)``; ``adapter_pos`` holds
        the same names). One row per bin; ``Position`` is the
        :func:`~fastqc_pb.grouping.group_label` of the bin.

        ``status``: ``"fail"`` if any value is > ``adapter.error``; ``"warn"`` if >
        ``adapter.warn``.

        When the span is <= 0 (all reads shorter than the longest adapter), the table has
        no rows and the status is ``"warn"`` (FastQC 0.12.1 does exactly this).
    """
    raise NotImplementedError
