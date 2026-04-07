#!/usr/bin/env python3
"""Prokka stage entrypoint."""

from __future__ import annotations

import sys

from inphared.pipeline import main_run_prokka


def main(argv: list[str] | None = None) -> int:
    """Forward CLI arguments to the shared Prokka-stage implementation."""
    if argv is not None:
        old_argv = sys.argv[:]
        try:
            sys.argv = [old_argv[0], *argv]
            return main_run_prokka()
        finally:
            sys.argv = old_argv
    return main_run_prokka()


if __name__ == "__main__":
    raise SystemExit(main())
