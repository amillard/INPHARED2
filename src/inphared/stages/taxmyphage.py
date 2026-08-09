#!/usr/bin/env python3
"""Merge-only TaxMyPhage stage entrypoint."""

from __future__ import annotations

import sys

from inphared.pipeline import main_run_taxmyphage


def main(argv: list[str] | None = None) -> int:
    """Forward arguments to the merge-only TaxMyPhage implementation."""
    if argv is None:
        return main_run_taxmyphage()
    original_argv = sys.argv[:]
    try:
        sys.argv = [original_argv[0], *argv]
        return main_run_taxmyphage()
    finally:
        sys.argv = original_argv


if __name__ == "__main__":
    raise SystemExit(main())
