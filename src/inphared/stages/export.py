#!/usr/bin/env python3
"""Export stage entrypoint."""

from __future__ import annotations

import sys

from inphared.pipeline import main_export_outputs


def main(argv: list[str] | None = None) -> int:
    """Forward CLI arguments to the shared export-stage implementation."""
    if argv is not None:
        old_argv = sys.argv[:]
        try:
            sys.argv = [old_argv[0], *argv]
            return main_export_outputs()
        finally:
            sys.argv = old_argv
    return main_export_outputs()


if __name__ == "__main__":
    raise SystemExit(main())
