"""Each QC module on its own vs FastQC 0.12.1, on every synthetic fixture.

Tables come from the pure-Python reference builder, so these tests exercise only the
module code (not reader/aggregate). Tolerances: helpers.fastqc_parser.TOLERANCES.
"""

from __future__ import annotations

import pytest

from fastqc_pb.config import Config
from fastqc_pb.modules import MODULE_ORDER
from helpers.fastqc_parser import ParsedModule, ParsedReport, compare_modules
from helpers.reference import default_limits, reference_tables
from helpers.synthetic import FILES

CASES = [
    pytest.param(fname, name, fn, id=f"{fname.split('.')[0]}-{name.replace(' ', '_')}")
    for fname in FILES
    for name, fn, _ in MODULE_ORDER
]


def to_parsed(result) -> ParsedModule:
    """A ModuleResult as the parser would see it after rendering (empty table: no header)."""
    rows = [[str(c) for c in row] for row in result.table.rows()]
    columns = list(result.table.columns) if rows else []
    return ParsedModule(
        result.name, result.status, {k: str(v) for k, v in result.extra.items()}, columns, rows
    )


@pytest.mark.parametrize(("fname", "name", "compute"), CASES)
def test_module_matches_fastqc(golden, fname, name, compute) -> None:
    builder, _ = FILES[fname]
    tables = reference_tables(builder(), filename=fname)
    result = compute(tables, Config(), default_limits())
    g = golden(fname.split(".")[0])
    if name not in g.modules:
        assert result is None, f"FastQC omits {name!r} for {fname}"
        return
    assert result is not None
    assert result.name == name
    diffs = compare_modules(
        ParsedReport("", {name: to_parsed(result)}), ParsedReport("", {name: g.modules[name]})
    )
    assert not diffs, "\n".join(diffs)
