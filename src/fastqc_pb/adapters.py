"""Adapter and contaminant lists (FastQC ``--adapters`` / ``--contaminants`` format)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import polars as pl

if TYPE_CHECKING:
    from importlib.resources.abc import Traversable

# Schema of a named-sequence table (used for both adapters and contaminants).
NAMED_SEQUENCES_SCHEMA = {
    "name": pl.String,  # e.g. "Illumina Universal Adapter" (an Adapter Content column)
    "seq": pl.String,  # the sequence, uppercase
}


def parse_named_sequences(text: str) -> pl.DataFrame:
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
    sequences : polars.DataFrame
        One row per data line, in file order, with schema
        :data:`NAMED_SEQUENCES_SCHEMA` (columns ``name`` and ``seq``).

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
        sequences.append((_name, _seq))
    return pl.DataFrame(sequences, schema=NAMED_SEQUENCES_SCHEMA, orient="row")


def read_named_sequences(source: str | Path | Traversable) -> pl.DataFrame:
    """Read and parse an adapter or contaminant file.

    Callers pass the path from the config, e.g. ``read_named_sequences(cfg.adapters_path)``;
    :class:`~fastqc_pb.config.Config` supplies the bundled defaults.

    Parameters
    ----------
    source : str, Path or Traversable
        A user file (FastQC ``--adapters`` / ``--contaminants``), or a bundled
        resource such as :data:`~fastqc_pb.config.DEFAULT_ADAPTERS_FILE` or
        :data:`~fastqc_pb.config.DEFAULT_CONTAMINANTS_FILE`.

    Returns
    -------
    sequences : polars.DataFrame
        The parsed entries, in file order (see :func:`parse_named_sequences`).

    """
    if isinstance(source, str):
        source = Path(source)
    return parse_named_sequences(source.read_text())
