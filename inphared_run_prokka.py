#!/usr/bin/env python3
"""
Thin wrapper: run Prokka on accepted INPHARED genomes.
"""

from __future__ import annotations

from inphared_lib import main_run_prokka


if __name__ == "__main__":
    raise SystemExit(main_run_prokka())
