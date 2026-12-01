"""Adapter and contaminant lists (FastQC ``--adapters`` / ``--contaminants`` format)."""

from __future__ import annotations

from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path

DEFAULT_ADAPTERS_FILE = files("fastqc_pb") / "data" / "adapters.tsv"
DEFAULT_CONTAMINANTS_FILE = files("fastqc_pb") / "data" / "contaminants.tsv"


@dataclass(frozen=True)
class Adapter:
    """A named sequence (used for both adapters and contaminants)."""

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

    Raises ``ValueError`` for a non-comment line with fewer than two fields.
    """
    raise NotImplementedError


def load_adapters(path: str | Path | None = None) -> list[Adapter]:
    """Load adapters from ``path``, or the bundled ``data/adapters.tsv`` if ``None``."""
    raise NotImplementedError


def load_contaminants(path: str | Path | None = None) -> list[Adapter]:
    """Load contaminants from ``path``, or the bundled ``data/contaminants.tsv`` if ``None``."""
    raise NotImplementedError
