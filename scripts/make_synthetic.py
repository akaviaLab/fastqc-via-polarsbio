#!/usr/bin/env python
"""Write the deterministic synthetic test inputs into ``tests/data/synthetic/``.

The fixtures are defined in ``tests/helpers/synthetic.py``. The written files are
committed; rerun this (then ``scripts/make_golden.py``) only after changing a fixture.

    python scripts/make_synthetic.py [--dest DIR]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tests"))

from helpers.synthetic import write_all  # noqa: E402

DEFAULT_DEST = REPO_ROOT / "tests" / "data" / "synthetic"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dest", type=Path, default=DEFAULT_DEST)
    args = ap.parse_args(argv)
    for p in write_all(args.dest):
        print(f"wrote  {p.relative_to(REPO_ROOT) if p.is_relative_to(REPO_ROOT) else p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
