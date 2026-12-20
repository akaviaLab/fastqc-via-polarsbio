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
    table : polars.DataFrame
        The table rows. Its column names are the FastQC header names, in FastQC order
        (written after ``#``).
    extra : dict of {str: object}
        Extra ``#Key<TAB>value`` lines written before the column header,
        e.g. ``{"Total Deduplicated Percentage": 87.3}`` for the duplication module.
        Keys are written without the leading ``#``.
    """

    name: str
    status: Status
    table: pl.DataFrame
    extra: dict[str, object] = field(default_factory=dict)
