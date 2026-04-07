#!/usr/bin/env python3
"""Compatibility wrapper for the packaged run-prokka entrypoint."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
# Keep the root wrapper runnable without requiring editable installation first.
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from inphared.stages.prokka import main


if __name__ == "__main__":
    raise SystemExit(main())
