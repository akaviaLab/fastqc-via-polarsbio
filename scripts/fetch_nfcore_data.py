#!/usr/bin/env python
"""Download the nf-core/modules ``fastqc`` test inputs into ``tests/data/nfcore/``.

Idempotent: files that already exist (non-empty) are skipped. Exit code 1 if any
download fails.

    python scripts/fetch_nfcore_data.py [--dest DIR] [--force]
"""

from __future__ import annotations

import argparse
import shutil
import sys
import urllib.request
from pathlib import Path

BASE_URL = (
    "https://raw.githubusercontent.com/nf-core/test-datasets/modules/"
    "data/genomics/sarscov2/illumina/"
)

#: Paths relative to BASE_URL. Saved flat (basename only) into the destination.
FILES = [
    "fastq/test_1.fastq.gz",
    "fastq/test_2.fastq.gz",
    "fastq/test2_1.fastq.gz",
    "fastq/test2_2.fastq.gz",
    "fastq/test_interleaved.fastq.gz",
    "bam/test.paired_end.sorted.bam",
]

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DEST = REPO_ROOT / "tests" / "data" / "nfcore"


def fetch(rel: str, dest_dir: Path, force: bool = False, timeout: float = 60.0) -> Path:
    """Download one file to ``dest_dir/<basename>`` (via a temp file, then rename)."""
    dest = dest_dir / Path(rel).name
    if dest.exists() and dest.stat().st_size > 0 and not force:
        print(f"skip   {dest.name} (exists)")
        return dest
    url = BASE_URL + rel
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "fastqc-pb-test-fetch"})
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp, "wb") as out:
        shutil.copyfileobj(resp, out)
    tmp.replace(dest)
    print(f"fetch  {dest.name} ({dest.stat().st_size:,} bytes)")
    return dest


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dest", type=Path, default=DEFAULT_DEST)
    ap.add_argument("--force", action="store_true", help="re-download existing files")
    args = ap.parse_args(argv)

    args.dest.mkdir(parents=True, exist_ok=True)
    failed = []
    for rel in FILES:
        try:
            fetch(rel, args.dest, force=args.force)
        except Exception as exc:  # network errors, 404s, ...
            print(f"FAILED {rel}: {exc}", file=sys.stderr)
            failed.append(rel)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
