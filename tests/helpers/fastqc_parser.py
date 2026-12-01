"""Parse ``fastqc_data.txt`` and compare two reports with tolerances."""

from __future__ import annotations

import math
from dataclasses import dataclass, field


@dataclass
class ParsedModule:
    """One ``>>Module ... >>END_MODULE`` block.

    Attributes
    ----------
    name : str
        Module name.
    status : str
        ``"pass"``, ``"warn"`` or ``"fail"``.
    extras : dict of {str: str}
        ``#Key<TAB>value`` lines before the column header (key without ``#``).
    columns : list of str
        Column names (empty when the block has no ``#`` header line).
    rows : list of list of str
        Data rows, split on TAB.
    """

    name: str
    status: str
    extras: dict[str, str] = field(default_factory=dict)
    columns: list[str] = field(default_factory=list)
    rows: list[list[str]] = field(default_factory=list)


@dataclass
class ParsedReport:
    """A whole ``fastqc_data.txt``.

    Attributes
    ----------
    version : str
        Text after ``##FastQC``.
    modules : dict of {str: ParsedModule}
        Modules by name, in file order.
    """

    version: str
    modules: dict[str, ParsedModule]

    def basic(self, measure: str) -> str:
        """Look up a Basic Statistics value.

        Parameters
        ----------
        measure : str
            E.g. ``"Total Sequences"``.

        Returns
        -------
        value : str
            The value column for that measure.
        """
        for row in self.modules["Basic Statistics"].rows:
            if row[0] == measure:
                return row[1]
        raise KeyError(measure)


def parse_fastqc_data(text: str) -> ParsedReport:
    """Parse ``fastqc_data.txt``.

    Within a module, every ``#`` line except the last is an extra; the last ``#`` line
    is the column header. A block with a single ``#`` line has no extras.

    Parameters
    ----------
    text : str
        File contents.

    Returns
    -------
    report : ParsedReport
        Parsed modules in file order.

    Raises
    ------
    ValueError
        Missing ``##FastQC`` header, unterminated module, or text outside modules.
    """
    lines = text.splitlines()
    if not lines or not lines[0].startswith("##FastQC"):
        raise ValueError("missing ##FastQC header")
    version = lines[0].split("\t", 1)[1] if "\t" in lines[0] else ""
    modules: dict[str, ParsedModule] = {}
    current: ParsedModule | None = None
    hashes: list[str] = []
    for line in lines[1:]:
        if line.startswith(">>END_MODULE"):
            if current is None:
                raise ValueError("END_MODULE without module")
            if hashes:
                *extra_lines, header = hashes
                current.columns = header[1:].split("\t")
                for e in extra_lines:
                    k, _, v = e[1:].partition("\t")
                    current.extras[k] = v
            modules[current.name] = current
            current, hashes = None, []
        elif line.startswith(">>"):
            if current is not None:
                raise ValueError(f"module {current.name!r} not terminated")
            name, _, status = line[2:].partition("\t")
            current = ParsedModule(name, status)
        elif current is None:
            if line.strip():
                raise ValueError(f"text outside a module: {line!r}")
        elif line.startswith("#") and not current.rows:
            hashes.append(line)
        else:
            current.rows.append(line.split("\t"))
    if current is not None:
        raise ValueError(f"module {current.name!r} not terminated")
    return ParsedReport(version, modules)


#: (absolute, relative) tolerance per module; a cell matches when
#: ``|ours - golden| <= abs + rel * |golden|``. Missing modules compare exactly.
TOLERANCES: dict[str, tuple[float, float]] = {
    "Per base sequence quality": (0.5, 0.0),
    "Per tile sequence quality": (0.5, 0.0),
    "Per base sequence content": (1.0, 0.0),
    "Per sequence GC content": (2.0, 0.05),
    "Per base N content": (1.0, 0.0),
    "Sequence Duplication Levels": (5.0, 0.0),
    "Overrepresented sequences": (1.0, 0.0),
    "Adapter Content": (1.0, 0.0),
}

#: (module, column) overrides of :data:`TOLERANCES`.
COLUMN_TOLERANCES: dict[tuple[str, str], tuple[float, float]] = {
    ("Overrepresented sequences", "Count"): (0.0, 0.0),
}

#: (module, column) pairs that are not compared. Our contaminant list differs from
#: FastQC's GPL list, so "Possible Source" legitimately differs.
IGNORED_COLUMNS: set[tuple[str, str]] = {("Overrepresented sequences", "Possible Source")}


def _num(s: str) -> float | None:
    try:
        return float(s)
    except ValueError:
        return None


def _close(a: str, b: str, tol: tuple[float, float]) -> bool:
    if a == b:
        return True
    x, y = _num(a), _num(b)
    if x is None or y is None:
        return False
    if math.isnan(x) or math.isnan(y):
        return math.isnan(x) and math.isnan(y)
    return abs(x - y) <= tol[0] + tol[1] * abs(y)


def compare_modules(
    ours: ParsedReport,
    golden: ParsedReport,
    ignore_basic: frozenset[str] = frozenset(),
) -> list[str]:
    """Differences between two reports, as readable strings (empty list = match).

    Checks: same modules in the same order; identical statuses, columns and extra keys;
    same row count; identical first column (labels); other cells within
    :data:`TOLERANCES` (exact for modules not listed, e.g. Basic Statistics,
    Per sequence quality scores, Sequence Length Distribution).

    Parameters
    ----------
    ours : ParsedReport
        Our parsed output.
    golden : ParsedReport
        FastQC's parsed output.
    ignore_basic : frozenset of str, default frozenset()
        Basic Statistics measures to skip (e.g. ``{"Filename"}`` for a renamed input).

    Returns
    -------
    diffs : list of str
        One message per difference (at most 5 cell messages per module).
    """
    diffs: list[str] = []
    if list(ours.modules) != list(golden.modules):
        diffs.append(
            f"modules differ:\n  ours:   {list(ours.modules)}\n  golden: {list(golden.modules)}"
        )
    for name, g in golden.modules.items():
        o = ours.modules.get(name)
        if o is None:
            continue
        if o.status != g.status:
            diffs.append(f"[{name}] status {o.status!r} != golden {g.status!r}")
        if o.columns != g.columns:
            diffs.append(f"[{name}] columns {o.columns} != golden {g.columns}")
            continue
        if set(o.extras) != set(g.extras):
            diffs.append(f"[{name}] extras {sorted(o.extras)} != golden {sorted(g.extras)}")
        tol = TOLERANCES.get(name, (0.0, 0.0))
        for k in g.extras.keys() & o.extras.keys():
            if not _close(o.extras[k], g.extras[k], tol):
                diffs.append(f"[{name}] #{k}: {o.extras[k]} != golden {g.extras[k]}")
        if len(o.rows) != len(g.rows):
            diffs.append(f"[{name}] {len(o.rows)} rows != golden {len(g.rows)}")
            continue
        cell_diffs = []
        for orow, grow in zip(o.rows, g.rows, strict=True):
            if name == "Basic Statistics" and grow and grow[0] in ignore_basic:
                continue
            if len(orow) != len(grow):
                cell_diffs.append(f"row {grow[0]!r}: {len(orow)} cells != {len(grow)}")
                continue
            if orow[0] != grow[0]:
                cell_diffs.append(f"label {orow[0]!r} != golden {grow[0]!r}")
                continue
            for col, a, b in zip(g.columns[1:], orow[1:], grow[1:], strict=True):
                if (name, col) in IGNORED_COLUMNS:
                    continue
                t = COLUMN_TOLERANCES.get((name, col), tol)
                if not _close(a, b, t):
                    cell_diffs.append(f"{grow[0]!r}/{col}: {a} != golden {b}")
        diffs += [f"[{name}] {d}" for d in cell_diffs[:5]]
        if len(cell_diffs) > 5:
            diffs.append(f"[{name}] ... {len(cell_diffs) - 5} more cell differences")
    return diffs
