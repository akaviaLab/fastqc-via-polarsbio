"""Writing and reading small FASTQ/BAM files for tests."""

from __future__ import annotations

import gzip
import shutil
import subprocess
import sys
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class Read:
    """One sequencing read.

    Attributes
    ----------
    name : str
        Read name without the leading ``@``.
    seq : str
        Bases.
    qual : str
        ASCII quality string, same length as ``seq``.
    flag : int, default 0
        SAM flag; used only when writing BAM.
    desc : str, default ""
        FASTQ header text after the name (written after a space; ignored for BAM).
    """

    name: str
    seq: str
    qual: str
    flag: int = 0
    desc: str = ""


def phred(scores: int | Iterable[int], n: int | None = None, offset: int = 33) -> str:
    """Quality string from Phred scores.

    Parameters
    ----------
    scores : int or iterable of int
        One score (repeated ``n`` times) or one score per base.
    n : int, optional
        Repeat count when ``scores`` is a single int.
    offset : int, default 33
        ASCII offset (33 Sanger, 64 Illumina 1.3/1.5).

    Returns
    -------
    qual : str
        The quality string.
    """
    if isinstance(scores, int):
        if n is None:
            raise ValueError("n is required with a single score")
        scores = [scores] * n
    return "".join(chr(s + offset) for s in scores)


def revcomp(seq: str) -> str:
    """Reverse complement (N stays N).

    Parameters
    ----------
    seq : str
        Bases.

    Returns
    -------
    rc : str
        The reverse complement.
    """
    return seq.translate(_COMPLEMENT)[::-1]


def fastq_text(reads: Iterable[Read]) -> str:
    """Render reads as FASTQ.

    Parameters
    ----------
    reads : iterable of Read
        The reads.

    Returns
    -------
    text : str
        Four lines per read, each ending with ``\\n``.
    """
    return "".join(
        f"@{r.name}{' ' + r.desc if r.desc else ''}\n{r.seq}\n+\n{r.qual}\n" for r in reads
    )


def _bgzip() -> str:
    exe = Path(sys.executable).with_name("bgzip")
    found = str(exe) if exe.exists() else shutil.which("bgzip")
    if not found:
        raise RuntimeError("bgzip not found (install htslib)")
    return found


def write_fastq(path: str | Path, reads: Iterable[Read], compress: str | None = None) -> Path:
    """Write reads as FASTQ.

    Parameters
    ----------
    path : str or Path
        Output file.
    reads : iterable of Read
        The reads.
    compress : {"gzip", "bgzf"}, optional
        ``"gzip"``: plain gzip. ``"bgzf"``: blocked gzip via ``bgzip``, plus a ``.gzi``
        index next to the file (``<path>.gzi``). ``None``: uncompressed.

    Returns
    -------
    path : Path
        The written file.
    """
    path = Path(path)
    text = fastq_text(reads).encode()
    if compress is None:
        path.write_bytes(text)
    elif compress == "gzip":
        # mtime=0 keeps the bytes reproducible
        with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
            gz.write(text)
    elif compress == "bgzf":
        with open(path, "wb") as out:
            subprocess.run(  # noqa: S603
                [_bgzip(), "-c", "-i", "-I", f"{path}.gzi"],
                input=text,
                stdout=out,
                check=True,
            )
    else:
        raise ValueError(f"unknown compress={compress!r}")
    return path


def read_fastq(path: str | Path) -> list[Read]:
    """Parse a (possibly gzip/BGZF-compressed) FASTQ file.

    Parameters
    ----------
    path : str or Path
        FASTQ file; ``.gz`` / ``.bgz`` names are decompressed.

    Returns
    -------
    reads : list of Read
        The reads, in file order. Like polars-bio, the header is split at the first
        whitespace into ``name`` and ``desc``.
    """
    path = Path(path)
    opener = gzip.open if path.suffix in (".gz", ".bgz") else open
    with opener(path, "rt") as fh:
        lines = fh.read().split("\n")
    reads = []
    for i in range(0, len(lines) - 3, 4):
        header, seq, _, qual = lines[i : i + 4]
        name, _, desc = header[1:].partition(" ")
        reads.append(Read(name, seq, qual, desc=desc))
    return reads


def write_bam(path: str | Path, reads: Iterable[Read], ref_len: int = 100_000) -> Path:
    """Write reads as an unsorted BAM with one reference sequence ``chr1``.

    ``seq``/``qual`` are written **as given** (for a reverse-strand read, pass the
    reverse-complemented sequence and reversed quality, as an aligner would store it).
    Reads with flag ``0x4`` are written unmapped; all others are mapped to ``chr1`` at
    an arbitrary position with an all-``M`` CIGAR.

    Parameters
    ----------
    path : str or Path
        Output file.
    reads : iterable of Read
        The reads (``flag`` is used).
    ref_len : int, default 100_000
        Length of ``chr1`` in the header.

    Returns
    -------
    path : Path
        The written file.
    """
    import pysam

    path = Path(path)
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": ref_len}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for i, r in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = r.name
            a.query_sequence = r.seq
            a.flag = r.flag
            if r.flag & 0x4:
                a.reference_id = -1
                a.reference_start = -1
                a.mapping_quality = 0
            else:
                a.reference_id = 0
                a.reference_start = (i * 10) % (ref_len - len(r.seq) - 1)
                a.mapping_quality = 60
                a.cigartuples = [(0, len(r.seq))]
            a.query_qualities = pysam.qualitystring_to_array(r.qual)
            bam.write(a)
    return path
