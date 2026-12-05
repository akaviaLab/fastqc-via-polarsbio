"""Reading FASTQ / BAM through polars-bio."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import polars as pl

from fastqc_pb.config import Format

#: Columns every LazyFrame returned by :func:`scan_reads` has, in this order (all String).
#: ``description`` is the header text after the first whitespace (``None`` when absent,
#: and always ``None`` for BAM); FastQC needs it to find Illumina tiles.
READ_COLUMNS = ("name", "description", "sequence", "quality_scores")


@dataclass(frozen=True)
class Encoding:
    """A quality encoding as FastQC reports it.

    Attributes
    ----------
    name : str
        The exact string FastQC prints for ``Encoding`` in Basic Statistics,
        e.g. ``"Sanger / Illumina 1.9"`` or ``"Illumina 1.5"``.
    offset : int
        ASCII offset to subtract to get Phred scores (33 or 64).
    """

    name: str
    offset: int


def detect_format(path: str | Path) -> Format:
    """Guess the input format from the file name.

    Parameters
    ----------
    path : str or Path
        Input file. Only its name is looked at.

    Returns
    -------
    fmt : {"fastq", "bam"}
        Never ``"auto"``. ``"bam"`` for ``.bam``; ``"fastq"`` for ``.fastq``, ``.fq`` and their
        ``.gz`` / ``.bgz`` variants.

    Raises
    ------
    ValueError
        The extension is not recognised.
    """
    raise NotImplementedError


def scan_reads(path: str | Path, fmt: Format = "auto") -> pl.LazyFrame:
    """Lazily scan reads with polars-bio.

    FASTQ: ``pb.scan_fastq`` already yields ``name``, ``description``, ``sequence`` and
    ``quality_scores``.

    BAM: ``pb.scan_bam`` yields the sequence as stored, i.e. on the reference
    forward strand, plus a ``flags`` column. Like FastQC 0.12.1 (checked on a toy BAM):

    * reads with flag ``0x10`` (reverse strand) are reverse-complemented and their
      quality string is reversed, so they look like the original read;
    * **every** record is kept: unmapped (``0x4``), secondary (``0x100``) and
      supplementary (``0x800``) included.

    Parameters
    ----------
    path : str or Path
        FASTQ (plain, ``.gz`` or ``.bgz``) or BAM file.
    fmt : {"auto", "fastq", "bam"}, default "auto"
        ``"fastq"``, ``"bam"``, or ``"auto"`` to use :func:`detect_format`.

    Returns
    -------
    reads : polars.LazyFrame
        LazyFrame with exactly the columns in :data:`READ_COLUMNS`, in that order (all
        String). ``quality_scores`` is the raw ASCII quality string (no offset applied).
        ``description`` is ``None`` for BAM.

    Raises
    ------
    FileNotFoundError
        ``path`` does not exist.
    ValueError
        ``fmt="auto"`` and the format cannot be determined.
    """
    raise NotImplementedError


def detect_encoding(min_char: int) -> Encoding:
    """Pick the quality encoding from the lowest quality character in the file.

    Follows FastQC's ``PhredEncoding.getFastQEncodingOffset``:

    * ``min_char < 33``   -> ``ValueError`` (no known encoding)
    * ``min_char < 64``   -> ``Encoding("Sanger / Illumina 1.9", 33)``
    * ``min_char == 65``  -> ``Encoding("Illumina 1.3", 64)``  (``'A'``, offset + 1)
    * ``min_char <= 126`` -> ``Encoding("Illumina 1.5", 64)``  (i.e. ``64`` or ``>= 66``)
    * otherwise           -> ``ValueError``

    Parameters
    ----------
    min_char : int
        ASCII code of the lowest quality character seen.

    Returns
    -------
    encoding : Encoding
        The matching :class:`Encoding` (its ``name`` and ``offset``).

    Raises
    ------
    ValueError
        ``min_char`` is below 33 or above 126.
    """
    raise NotImplementedError
