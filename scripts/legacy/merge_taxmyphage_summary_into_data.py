#!/usr/bin/env python3
"""Merge TaxMyPhage summary taxonomy into an INPHARED data table."""

from __future__ import annotations

from pathlib import Path
import sys

import argparse

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from inphared.pipeline import merge_taxmyphage_summary_into_tsv


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for a standalone TaxMyPhage merge."""
    parser = argparse.ArgumentParser(description="Merge TaxMyPhage summary taxonomy into an INPHARED data TSV.")
    parser.add_argument("--data-tsv", required=True, help="Path to INPHARED data TSV to update.")
    parser.add_argument("--summary-tsv", required=True, help="Path to TaxMyPhage Summary_taxonomy.tsv.")
    parser.add_argument("--out-tsv", required=True, help="Path to write merged TSV.")
    return parser.parse_args()


def main() -> int:
    """Run the merge helper against one INPHARED data table."""
    args = parse_args()
    data_tsv = Path(args.data_tsv).expanduser()
    summary_tsv = Path(args.summary_tsv).expanduser()
    out_tsv = Path(args.out_tsv).expanduser()
    merge_taxmyphage_summary_into_tsv(data_tsv=data_tsv, summary_tsv=summary_tsv, out_tsv=out_tsv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
