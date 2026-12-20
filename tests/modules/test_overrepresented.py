"""Overrepresented sequences."""

from __future__ import annotations

import random

import pytest

from fastqc_pb.modules import overrepresented
from helpers.fastq import Read, phred, revcomp
from helpers.modules import get_rows, run_module
from helpers.reference import named_sequences

UNIVERSAL = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"  # 34bp, in the bundled contaminant list
CONTAMINANTS = named_sequences(("Illumina Universal Adapter", UNIVERSAL), ("Poly", "A" * 30))


def rand(rng, n=50) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def build(counts: dict[str, int], total: int, seed=1) -> list[Read]:
    rng = random.Random(seed)  # noqa: S311
    seqs = [s for s, n in counts.items() for _ in range(n)]
    seqs += [rand(rng) for _ in range(total - len(seqs))]
    rng.shuffle(seqs)
    return [Read(f"r{i}", s, phred(30, len(s))) for i, s in enumerate(seqs)]


X, Y = "ACGTTGCA" * 6 + "AC", "TTGGCCAA" * 6 + "TT"


def test_exact_rows_and_fail() -> None:
    res = run_module(overrepresented, build({X: 20, Y: 5}, 1000))
    assert res.name == "Overrepresented sequences"
    assert res.table.columns == ["Sequence", "Count", "Percentage", "Possible Source"]
    assert res.table.schema == overrepresented.SCHEMA
    assert get_rows(res) == [(X, 20, 2.0, "No Hit"), (Y, 5, 0.5, "No Hit")]
    assert res.status == "fail"


def test_warn_when_only_below_error() -> None:
    res = run_module(overrepresented, build({Y: 5}, 1000))
    assert [r[0] for r in get_rows(res)] == [Y]
    assert res.status == "warn"


def test_pass_with_empty_table() -> None:
    res = run_module(overrepresented, build({}, 1000))  # each unique read is 0.1%: not > 0.1
    assert res.table.height == 0
    assert res.table.columns == ["Sequence", "Count", "Percentage", "Possible Source"]
    assert res.table.schema == overrepresented.SCHEMA
    assert res.status == "pass"


def test_ties_sorted_by_sequence() -> None:
    a, b = "C" * 50, "A" * 50
    got = get_rows(run_module(overrepresented, build({a: 3, b: 3}, 1000)))
    assert [r[0] for r in got] == [b, a]


def test_long_reads_truncated_to_50() -> None:
    rng = random.Random(3)  # noqa: S311
    head = rand(rng, 50)
    reads = [Read(f"r{i}", head + rand(rng, 50), phred(30, 100)) for i in range(20)]
    reads += [Read(f"u{i}", rand(rng, 100), phred(30, 100)) for i in range(980)]
    got = get_rows(run_module(overrepresented, reads))
    assert got[0][:3] == (head, 20, 2.0)


def test_possible_source_from_contaminants() -> None:
    query = UNIVERSAL + "GATTACAGATTACAGA"
    got = get_rows(run_module(overrepresented, build({query: 20}, 1000)))
    assert got[0][3] == "Illumina Universal Adapter (100% over 34bp)"


@pytest.mark.parametrize(
    ("seq", "hit"),
    [
        (UNIVERSAL, "Illumina Universal Adapter (100% over 34bp)"),
        (UNIVERSAL[:25], "Illumina Universal Adapter (100% over 25bp)"),
        (revcomp(UNIVERSAL[:25]), "Illumina Universal Adapter (100% over 25bp)"),
        ("TTT" + UNIVERSAL + "GGG", "Illumina Universal Adapter (100% over 34bp)"),
        (UNIVERSAL[:10] + "T" + UNIVERSAL[11:25], "Illumina Universal Adapter (96% over 25bp)"),
        (UNIVERSAL[:5] + "T" + UNIVERSAL[6:15] + "T" + UNIVERSAL[16:25], "No Hit"),
        ("ACGTTGCA" * 6, "No Hit"),
        ("A" * 40, "Poly (100% over 30bp)"),
    ],
)
def test_find_contaminant(seq, hit) -> None:
    assert overrepresented.find_contaminant(seq, CONTAMINANTS) == hit


def test_find_contaminant_first_in_list_wins() -> None:
    cs = named_sequences(("First", "GATTACAGATTACAGATTACA"), ("Second", "GATTACAGATTACAGATTACA"))
    assert overrepresented.find_contaminant("GATTACAGATTACAGATTACA", cs).startswith("First ")
