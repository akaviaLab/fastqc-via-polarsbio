"""Adapter and contaminant lists (FastQC ``--adapters`` / ``--contaminants`` format)."""

from __future__ import annotations

from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from importlib.resources.abc import Traversable

DEFAULT_ADAPTERS_FILE = files("fastqc_pb") / "data" / "adapters.tsv"
DEFAULT_CONTAMINANTS_FILE = files("fastqc_pb") / "data" / "contaminants.tsv"


@dataclass(frozen=True)
class Adapter:
    """A named sequence (used for both adapters and contaminants).

    Attributes
    ----------
    name : str
        Display name, e.g. ``"Illumina Universal Adapter"`` (an Adapter Content column).
    seq : str
        The sequence, uppercase.

    """

    name: str
    seq: str


def parse_named_sequences(text: str) -> list[Adapter]:
    """Parse FastQC's adapter/contaminant format.

    * Skip blank lines and lines starting with ``#``.
    * Fields are separated by one or more TABs (FastQC's own files pad with
      several tabs). The first field is the name; the last non-empty field is
      the sequence.
    * Names are stripped; sequences are stripped and uppercased.
    * Order is preserved (it determines column order in Adapter Content).

    Parameters
    ----------
    text : str
        Contents of an adapter or contaminant file.

    Returns
    -------
    sequences : list of Adapter
        One :class:`Adapter` per data line, in file order.

    Raises
    ------
    ValueError
        A non-comment line has fewer than two fields.

    """
    lines = text.split("\n")
    sequences = []
    for line_num, raw in enumerate(lines, 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        where = f"{line_num}:{line}"
        fields = [x for x in line.split("\t") if x != ""]
        if len(fields) != 2:  # noqa: PLR2004
            msg = f"{where}: expected 2 fields (name sequence), got {line!r}"
            raise ValueError(msg)
        _name, _seq = [x.strip() for x in fields]
        _seq = _seq.upper()
        sequences.append(Adapter(_name, _seq))
    return sequences


def read_named_sequences(source: str | Path | Traversable) -> list[Adapter]:
    """Read and parse an adapter or contaminant file.

    Callers pick the default themselves, e.g.
    ``read_named_sequences(cfg.adapters_path or DEFAULT_ADAPTERS_FILE)``.

    Parameters
    ----------
    source : str, Path or Traversable
        A user file (FastQC ``--adapters`` / ``--contaminants``), or a bundled
        resource such as :data:`DEFAULT_ADAPTERS_FILE` or
        :data:`DEFAULT_CONTAMINANTS_FILE`.

    Returns
    -------
    sequences : list of Adapter
        The parsed entries, in file order (see :func:`parse_named_sequences`).

    """
    if isinstance(source, str):
        source = Path(source)
    return parse_named_sequences(source.read_text())
