"""``fastqc-pb`` command line."""

from __future__ import annotations

import argparse


def build_parser() -> argparse.ArgumentParser:
    """Arguments, named like FastQC's where they exist::

        fastqc-pb FILE [FILE ...] [-o DIR] [--nogroup] [-t N] [-f {fastq,bam}]
                  [--adapters F] [--contaminants F] [--limits F] [-q] [--version]

    ``-o/--outdir`` defaults to each input's own directory (as FastQC does).
    ``-f/--format`` defaults to auto-detect.
    """
    raise NotImplementedError


def main(argv: list[str] | None = None) -> int:
    """Entry point. Process each FILE (``pipeline.run`` then ``write_outputs``).

    Exit codes:
    * 0: every file processed;
    * 1: at least one file failed (missing, unreadable, or bad format). The others are
      still processed; an error naming the file goes to stderr.
    * 2: usage error (argparse's default).

    An explicit ``-o`` directory that does not exist is an error (as in FastQC);
    exit code 1.
    """
    raise NotImplementedError


if __name__ == "__main__":
    raise SystemExit(main())
