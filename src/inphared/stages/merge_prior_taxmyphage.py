#!/usr/bin/env python3
"""Merge prior TaxMyPhage data into an existing clean export."""

from __future__ import annotations

import sys

from inphared.pipeline import main_merge_prior_taxmyphage


def main(argv: list[str] | None = None) -> int:
    """Forward arguments to the prior-TaxMyPhage merge implementation."""
    if argv is None:
        return main_merge_prior_taxmyphage()
    original_argv = sys.argv[:]
    try:
        sys.argv = [original_argv[0], *argv]
        return main_merge_prior_taxmyphage()
    finally:
        sys.argv = original_argv


if __name__ == "__main__":
    raise SystemExit(main())
