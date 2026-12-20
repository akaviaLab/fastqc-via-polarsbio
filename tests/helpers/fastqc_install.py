"""Locate the FastQC installation, for tests that compare against its bundled files."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest


def fastqc_config_dir() -> Path | None:
    """FastQC's bundled Configuration/ directory, if FastQC is installed."""
    exe = Path(sys.executable).with_name("fastqc")
    exe = exe if exe.exists() else (Path(p) if (p := shutil.which("fastqc")) else None)
    if exe is None:
        return None
    cfg = exe.resolve().parent / "Configuration"
    return cfg if cfg.is_dir() else None


def require_fastqc_config_dir() -> Path:
    """:func:`fastqc_config_dir`, for tests marked :data:`needs_fastqc` (never ``None`` there)."""
    cfg = fastqc_config_dir()
    assert cfg is not None, "FastQC not installed; mark the test with @needs_fastqc"
    return cfg


needs_fastqc = pytest.mark.skipif(fastqc_config_dir() is None, reason="FastQC not installed")
