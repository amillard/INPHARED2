#!/usr/bin/env python3
"""
Thin wrapper: export INPHARED tables and annotation files.
"""

from __future__ import annotations

from inphared_lib import main_export_outputs


if __name__ == "__main__":
    raise SystemExit(main_export_outputs())
