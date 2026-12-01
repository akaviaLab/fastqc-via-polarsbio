"""Shared result types."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import polars as pl

Status = Literal["pass", "warn", "fail"]


@dataclass
class ModuleResult:
    """The output of one QC module, shaped like a block of ``fastqc_data.txt``.

    Attributes
    ----------
    name : str
        FastQC module name exactly as it appears after ``>>``,
        e.g. ``"Per base sequence quality"``.
    status : {"pass", "warn", "fail"}
        ``"pass"``, ``"warn"`` or ``"fail"``.
    columns : list of str
        Column header names, in FastQC order (written after ``#``).
    table : polars.DataFrame
        The table rows; its columns are ``columns`` in the same order.
    extra : dict of {str: object}
        Extra ``#Key<TAB>value`` lines written before the column header,
        e.g. ``{"Total Deduplicated Percentage": 87.3}`` for the duplication module.
        Keys are written without the leading ``#``.
    """

    name: str
    status: Status
    columns: list[str]
    table: pl.DataFrame
    extra: dict[str, object] = field(default_factory=dict)
