#!/usr/bin/env python
"""Run the real FastQC on every test input and store its outputs as goldens.

Inputs: every FASTQ/BAM file in ``tests/data/synthetic/`` and ``tests/data/nfcore/``
(run ``scripts/fetch_nfcore_data.py`` first for the latter).

Output, per input, in ``tests/golden/<stem>/``:
``fastqc_data.txt`` and ``summary.txt``, where ``<stem>`` is the name FastQC gave
its output folder (minus ``_fastqc``). ``tests/golden/VERSION`` records the
FastQC version. The goldens are committed, so tests don't need Java.

    python scripts/make_golden.py [--fastqc PATH] [--only NAME ...]
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
INPUT_DIRS = [REPO_ROOT / "tests" / "data" / "synthetic", REPO_ROOT / "tests" / "data" / "nfcore"]
GOLDEN_DIR = REPO_ROOT / "tests" / "golden"
INPUT_PATTERN = re.compile(r"\.(fastq|fq)(\.gz)?$|\.bam$")
EXPECTED_VERSION = "0.12.1"


def fastqc_version(fastqc: str) -> str:
    out = subprocess.run([fastqc, "--version"], capture_output=True, text=True, check=True)
    m = re.search(r"v?(\d+\.\d+\.\d+)", out.stdout)
    if not m:
        raise RuntimeError(f"cannot parse FastQC version from {out.stdout!r}")
    return m.group(1)


def find_inputs(only: set[str] | None) -> list[Path]:
    files = []
    for d in INPUT_DIRS:
        if not d.is_dir():
            print(f"note: {d.relative_to(REPO_ROOT)} missing, skipped", file=sys.stderr)
            continue
        files += sorted(p for p in d.iterdir() if p.is_file() and INPUT_PATTERN.search(p.name))
    if only:
        files = [p for p in files if p.name in only]
    return files


def run_one(fastqc: str, src: Path) -> str:
    """Run FastQC on ``src``; copy outputs into tests/golden/<stem>/; return stem."""
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [fastqc, "--quiet", "--extract", "--outdir", tmp, str(src)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        out_dirs = [p for p in Path(tmp).iterdir() if p.is_dir() and p.name.endswith("_fastqc")]
        if res.returncode != 0 or len(out_dirs) != 1:
            raise RuntimeError(f"FastQC failed on {src.name}:\n{res.stdout}\n{res.stderr}")
        out = out_dirs[0]
        stem = out.name[: -len("_fastqc")]
        dest = GOLDEN_DIR / stem
        dest.mkdir(parents=True, exist_ok=True)
        for name in ("fastqc_data.txt", "summary.txt"):
            shutil.copyfile(out / name, dest / name)
    return stem


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    env_fastqc = Path(sys.executable).with_name("fastqc")  # same conda env as this Python
    default = str(env_fastqc) if env_fastqc.exists() else (shutil.which("fastqc") or "fastqc")
    ap.add_argument("--fastqc", default=default)
    ap.add_argument("--only", nargs="*", help="input file names to (re)generate")
    args = ap.parse_args(argv)

    version = fastqc_version(args.fastqc)
    if version != EXPECTED_VERSION:
        print(f"warning: FastQC {version}, goldens expect {EXPECTED_VERSION}", file=sys.stderr)

    inputs = find_inputs(set(args.only) if args.only else None)
    if not inputs:
        print("no inputs found", file=sys.stderr)
        return 1

    GOLDEN_DIR.mkdir(parents=True, exist_ok=True)
    (GOLDEN_DIR / "VERSION").write_text(version + "\n")
    failed = 0
    for src in inputs:
        try:
            stem = run_one(args.fastqc, src)
            print(f"ok     {src.name} -> tests/golden/{stem}/")
        except Exception as exc:
            print(f"FAILED {src.name}: {exc}", file=sys.stderr)
            failed += 1
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
