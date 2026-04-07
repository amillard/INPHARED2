#!/usr/bin/env python3
"""Build-database stage entrypoint."""

from __future__ import annotations

import sys

from inphared.pipeline import main_build_db


def main(argv: list[str] | None = None) -> int:
    """Forward CLI arguments to the shared build-db implementation."""
    if argv is not None:
        old_argv = sys.argv[:]
        try:
            sys.argv = [old_argv[0], *argv]
            return main_build_db()
        finally:
            sys.argv = old_argv
    return main_build_db()


if __name__ == "__main__":
    raise SystemExit(main())
