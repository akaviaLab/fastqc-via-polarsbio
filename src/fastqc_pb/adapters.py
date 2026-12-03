"""Adapter and contaminant lists (FastQC ``--adapters`` / ``--contaminants`` format)."""

from __future__ import annotations

from dataclasses import dataclass
from importlib.resources import files
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pathlib import Path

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
    raise NotImplementedError


def load_adapters(path: str | Path | None = None) -> list[Adapter]:
    """Load the adapters searched by Adapter Content.

    Parameters
    ----------
    path : str or Path, optional
        A user file (FastQC ``--adapters``), or ``None`` for the bundled
        ``data/adapters.tsv``.

    Returns
    -------
    adapters : list of Adapter
        The adapters, in file order.

    """
    raise NotImplementedError


def load_contaminants(path: str | Path | None = None) -> list[Adapter]:
    """Load the contaminants used for Overrepresented sequences' "Possible Source".

    Parameters
    ----------
    path : str or Path, optional
        A user file (FastQC ``--contaminants``), or ``None`` for the bundled
        ``data/contaminants.tsv``.

    Returns
    -------
    contaminants : list of Adapter
        The contaminants, in file order.

    """
    raise NotImplementedError
