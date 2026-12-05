"""Deterministic synthetic test inputs.

Each builder returns the reads **as FastQC sees them** (for the BAM fixture: in original
read orientation). :data:`FILES` maps each committed file in ``tests/data/synthetic/`` to
its builder and on-disk format; ``scripts/make_synthetic.py`` writes them, and
``scripts/make_golden.py`` runs real FastQC on them.

All fixtures have > 100 reads, so FastQC reports real percentiles (it writes NaN for
positions with <= 100 bases). Every FASTQ fixture except ``phred64`` contains a quality
character below 64 (Q30 = ``'?'`` or lower), because FastQC picks Illumina 1.3/1.5
encoding when the lowest character is >= 64 (a file of only Q32+ would be misread).
"""

from __future__ import annotations

import random
from collections.abc import Callable
from pathlib import Path

from helpers.fastq import Read, phred, revcomp, write_bam, write_fastq

ILLUMINA_UNIVERSAL = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"


def rand_seq(rng: random.Random, n: int, gc: float = 0.5) -> str:
    """Random bases with the given G+C probability.

    Parameters
    ----------
    rng : random.Random
        Seeded generator.
    n : int
        Length.
    gc : float, default 0.5
        Probability of G or C at each base.

    Returns
    -------
    seq : str
        The sequence.
    """
    return "".join(rng.choice("GC") if rng.random() < gc else rng.choice("AT") for _ in range(n))


def uniform_q30() -> list[Read]:
    """150 random 50bp reads, every base Q30 (``'?'``, so the encoding is Sanger)."""
    rng = random.Random(1)  # noqa: S311
    return [Read(f"u{i}", rand_seq(rng, 50), phred(30, 50)) for i in range(150)]


def mixed_lengths() -> list[Read]:
    """200 reads: one of length 0, the rest 20-60bp, random Q20-38."""
    rng = random.Random(2)  # noqa: S311
    reads = [Read("m0", "", "")]
    for i in range(1, 200):
        n = rng.randint(20, 60)
        reads.append(
            Read(f"m{i}", rand_seq(rng, n), phred([rng.randint(20, 38) for _ in range(n)]))
        )
    return reads


def n_heavy() -> list[Read]:
    """200 x 40bp, Q35. Position 5 is N in 30% of reads, position 20 in 8% (N bases Q2)."""
    rng = random.Random(3)  # noqa: S311
    reads = []
    for i in range(200):
        seq = list(rand_seq(rng, 40))
        qual = [35] * 40
        if i % 10 in (0, 1, 2):
            seq[4], qual[4] = "N", 2
        if i % 25 in (0, 1):
            seq[19], qual[19] = "N", 2
        reads.append(Read(f"n{i}", "".join(seq), phred(qual)))
    return reads


def phred64() -> list[Read]:
    """150 x 40bp in Illumina 1.5 encoding (offset 64, Phred 2-40, so min char ``'B'``)."""
    rng = random.Random(4)  # noqa: S311
    return [
        Read(f"p{i}", rand_seq(rng, 40), phred([rng.randint(2, 40) for _ in range(40)], offset=64))
        for i in range(150)
    ]


def illumina_tiles() -> list[Read]:
    """300 x 50bp with Casava 1.8 names on tiles 1101/1102/1103; tile 1103 is Q20, others Q36."""
    rng = random.Random(5)  # noqa: S311
    reads = []
    for i in range(300):
        tile = (1101, 1102, 1103)[i % 3]
        q = 20 if tile == 1103 else 36
        name = f"SIM:1:FCX:1:{tile}:{1000 + i}:{2000 + i}"
        reads.append(Read(name, rand_seq(rng, 50), phred(q, 50)))
    return reads


def sra_tiles() -> list[Read]:
    """150 x 40bp with SRA-style headers: the Illumina name (and tile) is in the description.

    ``@SRR000001.{i} SIM:1:FCX:2:{tile}:{x}:{y}/1``, tiles 2101/2102; tile 2102 is Q22, the
    other Q34 (like the nf-core test files, whose names alone carry no tile).
    """
    rng = random.Random(12)  # noqa: S311
    reads = []
    for i in range(150):
        tile = 2101 + i % 2
        q = 22 if tile == 2102 else 34
        desc = f"SIM:1:FCX:2:{tile}:{100 + i}:{200 + i}/1"
        reads.append(Read(f"SRR000001.{i + 1}", rand_seq(rng, 40), phred(q, 40), desc=desc))
    return reads


def adapter_tail() -> list[Read]:
    """200 x 60bp, Q30. 20% of reads carry the Illumina Universal adapter from position 41."""
    rng = random.Random(6)  # noqa: S311
    reads = []
    for i in range(200):
        seq = rand_seq(rng, 60)
        if i % 5 == 0:
            seq = seq[:40] + ILLUMINA_UNIVERSAL[:20]
        reads.append(Read(f"a{i}", seq, phred(30, 60)))
    return reads


#: (copies, number of distinct sequences) in :func:`duplicates`.
DUPLICATE_MULTIPLICITIES = [(1, 50), (2, 20), (5, 10), (20, 2)]


def duplicates() -> list[Read]:
    """180 x 50bp reads, Q30: 50 seqs x1, 20 seqs x2, 10 seqs x5, 2 seqs x20, shuffled."""
    rng = random.Random(7)  # noqa: S311
    seqs = []
    for copies, distinct in DUPLICATE_MULTIPLICITIES:
        for _ in range(distinct):
            seqs += [rand_seq(rng, 50)] * copies
    rng.shuffle(seqs)
    return [Read(f"d{i}", s, phred(30, 50)) for i, s in enumerate(seqs)]


def overrepresented() -> list[Read]:
    """1000 x 50bp, Q30: one sequence 20 times (2%), the other 980 unique."""
    rng = random.Random(8)  # noqa: S311
    hot = rand_seq(rng, 50)
    seqs = [hot] * 20 + [rand_seq(rng, 50) for _ in range(980)]
    rng.shuffle(seqs)
    return [Read(f"o{i}", s, phred(30, 50)) for i, s in enumerate(seqs)]


def gc_skewed() -> list[Read]:
    """400 x 100bp, Q30: 300 reads at ~70% GC and 100 at ~30% GC (bimodal)."""
    rng = random.Random(9)  # noqa: S311
    seqs = [rand_seq(rng, 100, 0.7) for _ in range(300)] + [
        rand_seq(rng, 100, 0.3) for _ in range(100)
    ]
    rng.shuffle(seqs)
    return [Read(f"g{i}", s, phred(30, 100)) for i, s in enumerate(seqs)]


def long_reads_200bp() -> list[Read]:
    """150 x 200bp (triggers grouping, interval 5); quality falls from ~Q38 to ~Q15."""
    rng = random.Random(10)  # noqa: S311
    reads = []
    for i in range(150):
        qual = [max(2, min(40, 38 - (p * 23) // 200 + rng.randint(-3, 3))) for p in range(200)]
        reads.append(Read(f"l{i}", rand_seq(rng, 200), phred(qual)))
    return reads


#: Flag pattern cycled over the BAM records: forward, reverse, unmapped, secondary,
#: supplementary, then a few plain forward/reverse ones.
BAM_FLAGS = [0, 16, 4, 256, 2048, 0, 16, 0]


def bam_reads() -> list[Read]:
    """150 x 40bp reads in **original** orientation (quality falls along the read).

    ``flag`` follows :data:`BAM_FLAGS`; see :func:`bam_records` for what is stored.
    """
    rng = random.Random(11)  # noqa: S311
    reads = []
    for i in range(150):
        qual = phred([max(2, 38 - p + rng.randint(-2, 2)) for p in range(40)])
        reads.append(Read(f"b{i}", rand_seq(rng, 40), qual, BAM_FLAGS[i % len(BAM_FLAGS)]))
    return reads


def bam_records() -> list[Read]:
    """:func:`bam_reads` as an aligner stores them: reverse-strand (0x10) reads are
    reverse-complemented and their qualities reversed."""
    return [
        Read(r.name, revcomp(r.seq), r.qual[::-1], r.flag) if r.flag & 0x10 else r
        for r in bam_reads()
    ]


#: file name -> (builder giving the reads as FastQC sees them, format).
#: format: "fastq", "gzip", "bgzf" or "bam".
FILES: dict[str, tuple[Callable[[], list[Read]], str]] = {
    "uniform_q30.fastq": (uniform_q30, "fastq"),
    "uniform_q30_gz.fastq.gz": (uniform_q30, "gzip"),
    "uniform_q30_bgzf.fastq.gz": (uniform_q30, "bgzf"),  # BGZF named .gz: FastQC can't read .bgz
    "mixed_lengths.fastq": (mixed_lengths, "fastq"),
    "n_heavy.fastq": (n_heavy, "fastq"),
    "phred64.fastq": (phred64, "fastq"),
    "illumina_tiles.fastq": (illumina_tiles, "fastq"),
    "sra_tiles.fastq": (sra_tiles, "fastq"),
    "adapter_tail.fastq": (adapter_tail, "fastq"),
    "duplicates.fastq": (duplicates, "fastq"),
    "overrepresented.fastq": (overrepresented, "fastq"),
    "gc_skewed.fastq": (gc_skewed, "fastq"),
    "long_reads_200bp.fastq": (long_reads_200bp, "fastq"),
    "reads_bam.bam": (bam_reads, "bam"),
}


def write_file(dest_dir: str | Path, name: str) -> Path:
    """Write one entry of :data:`FILES` into ``dest_dir``.

    Parameters
    ----------
    dest_dir : str or Path
        Output directory (must exist).
    name : str
        A key of :data:`FILES`.

    Returns
    -------
    path : Path
        The written file.
    """
    builder, fmt = FILES[name]
    path = Path(dest_dir) / name
    if fmt == "bam":
        return write_bam(path, bam_records())
    return write_fastq(path, builder(), compress=None if fmt == "fastq" else fmt)


def write_all(dest_dir: str | Path) -> list[Path]:
    """Write every entry of :data:`FILES` into ``dest_dir`` (created if needed).

    Parameters
    ----------
    dest_dir : str or Path
        Output directory.

    Returns
    -------
    paths : list of Path
        The written files.
    """
    Path(dest_dir).mkdir(parents=True, exist_ok=True)
    return [write_file(dest_dir, name) for name in FILES]
