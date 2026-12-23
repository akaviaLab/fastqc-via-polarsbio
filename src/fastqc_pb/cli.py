"""``fastqc-pb`` command line."""

from __future__ import annotations

import argparse


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser.

    Options are named like FastQC's where they exist::

        fastqc-pb FILE [FILE ...] [-o DIR] [--nogroup] [-t N] [-f {fastq,bam}]
                  [--adapters F] [--contaminants F] [--limits F] [-q] [--version]

    ``-o/--outdir`` defaults to each input's own directory (as FastQC does).
    ``-f/--format`` defaults to auto-detect.

    Returns
    -------
    parser : argparse.ArgumentParser
        The configured parser.
    """
    raise NotImplementedError


def main(argv: list[str] | None = None) -> int:
    """Entry point. Process each FILE (``pipeline.run`` then ``write_outputs``).

    A file that fails (missing, unreadable, bad format) gets an error naming it on
    stderr; the other files are still processed. An explicit ``-o`` directory that
    does not exist is an error (as in FastQC). Without ``--adapters`` /
    ``--contaminants``, the bundled lists are used (:class:`~fastqc_pb.config.Config`'s
    defaults, not ``None``).

    Parameters
    ----------
    argv : list of str, optional
        Arguments without the program name; ``None`` means ``sys.argv[1:]``.

    Returns
    -------
    exit_code : int
        0 if every file was processed; 1 if any file failed or ``-o`` does not
        exist; 2 for a usage error (argparse's default, raised as ``SystemExit(2)``).
    """
    raise NotImplementedError


if __name__ == "__main__":
    raise SystemExit(main())
