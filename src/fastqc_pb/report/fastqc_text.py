"""FastQC's ``fastqc_data.txt`` and ``summary.txt`` formats."""

from __future__ import annotations

from fastqc_pb.types import ModuleResult

#: Version string written after ``##FastQC``. MultiQC only needs the line to exist.
FASTQC_COMPAT_VERSION = "0.12.1"


def format_value(v: object) -> str:
    """Format a cell like FastQC (Java ``String.valueOf``).

    * ``float``: Java ``Double.toString``: ``30.0``, ``23.039857142857144``, ``NaN``.
      Python's ``repr`` agrees except for exponents: Java writes ``1.0E-5`` where Python
      writes ``1e-05``, and Java switches to exponent form below 1e-3 and at or above 1e7.
    * ``int`` -> ``str(v)``; ``str`` unchanged.

    Parameters
    ----------
    v : object
        A table cell.

    Returns
    -------
    text : str
        The cell as FastQC would print it.
    """
    raise NotImplementedError


def render_fastqc_data(results: list[ModuleResult], version: str = FASTQC_COMPAT_VERSION) -> str:
    r"""Render ``fastqc_data.txt``.

    The layout is::

        ##FastQC\t0.12.1
        >>Basic Statistics\tpass
        #Measure\tValue
        Filename\tx.fq
        ...
        >>END_MODULE
        >>Per base sequence quality\tpass
        ...

    For each module: ``>>{name}\t{status}``, then one ``#{key}\t{value}`` line per
    ``extra`` item, then ``#`` + tab-joined columns, then the rows (tab-joined,
    via :func:`format_value`), then ``>>END_MODULE``.

    A module whose table has **no rows** gets no ``#`` column line (FastQC writes just
    ``>>Overrepresented sequences\tpass`` then ``>>END_MODULE`` when nothing is
    overrepresented).

    Parameters
    ----------
    results : list of ModuleResult
        Module results in output order.
    version : str, default FASTQC_COMPAT_VERSION
        Written after ``##FastQC``.

    Returns
    -------
    text : str
        The whole file. Every line ends with ``\n``, including the last.
    """
    raise NotImplementedError


def render_summary(results: list[ModuleResult], filename: str) -> str:
    r"""Render ``summary.txt``.

    Parameters
    ----------
    results : list of ModuleResult
        Module results in output order.
    filename : str
        Input file name, written as the third column.

    Returns
    -------
    text : str
        One ``{STATUS}\t{module name}\t{filename}`` line per module, where STATUS is
        upper-case PASS/WARN/FAIL. Every line ends with ``\n``.
    """
    raise NotImplementedError
