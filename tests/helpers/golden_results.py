"""Turn parsed FastQC output back into ``ModuleResult`` objects (typed as documented)."""

from __future__ import annotations

from typing import cast, get_args

import polars as pl

from fastqc_pb.modules import overrepresented
from fastqc_pb.types import ModuleResult, Status
from helpers.fastqc_parser import ParsedModule, ParsedReport

#: How many leading columns are labels (strings), per module; the rest are floats.
_LABEL_COLS = {"Per tile sequence quality": 2}
#: Modules whose first column is an int (Per tile's "Tile" too).
_INT_FIRST = {"Per sequence quality scores", "Per sequence GC content"}


def _module_table(m: ParsedModule, as_strings: bool) -> pl.DataFrame:
    cols = list(zip(*m.rows, strict=True)) if m.rows else [[] for _ in m.columns]
    data = {}
    for i, name in enumerate(m.columns):
        values = list(cols[i])
        if as_strings or m.name == "Basic Statistics":
            data[name] = pl.Series(name, values, dtype=pl.String)
        elif m.name == "Overrepresented sequences":
            conv = {"Count": (int, pl.Int64), "Percentage": (float, pl.Float64)}.get(name)
            data[name] = pl.Series(
                name,
                [conv[0](v) for v in values] if conv else values,
                dtype=conv[1] if conv else pl.String,
            )
        elif i == 0 and (m.name in _INT_FIRST or m.name == "Per tile sequence quality"):
            data[name] = pl.Series(name, [int(v) for v in values], dtype=pl.Int64)
        elif i < _LABEL_COLS.get(m.name, 1):
            data[name] = pl.Series(name, values, dtype=pl.String)
        else:
            data[name] = pl.Series(name, [float(v) for v in values], dtype=pl.Float64)
    return pl.DataFrame(data)


def results_from_report(
    report: ParsedReport,
    columns_for_empty: dict[str, list[str]] | None = None,
    as_strings: bool = False,
) -> list[ModuleResult]:
    """Rebuild module results from a parsed report.

    Parameters
    ----------
    report : ParsedReport
        Parsed ``fastqc_data.txt``.
    columns_for_empty : dict of {str: list of str}, optional
        Column names for modules printed without a header (empty tables), by module name.
    as_strings : bool, default False
        Keep every cell as the original string (renders back byte-identically).

    Returns
    -------
    results : list of ModuleResult
        One per module, in file order. Extras keep their original strings when
        ``as_strings`` is true, else become floats.
    """
    out = []
    empty_cols = {
        overrepresented.NAME: overrepresented.SCHEMA.names(),
        **(columns_for_empty or {}),
    }
    for m in report.modules.values():
        mod = m
        if not m.columns:
            mod = ParsedModule(m.name, m.status, m.extras, empty_cols.get(m.name, []), [])
        if mod.status not in get_args(Status):
            raise ValueError(f"{mod.name}: bad status {mod.status!r}")
        status = cast(Status, mod.status)
        extra: dict[str, object] = {k: (v if as_strings else float(v)) for k, v in m.extras.items()}
        out.append(ModuleResult(mod.name, status, _module_table(mod, as_strings), extra))
    return out
