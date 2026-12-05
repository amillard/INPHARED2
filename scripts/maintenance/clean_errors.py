#!/usr/bin/env python3
"""Remove erroneous accession-prefixed directories from GenomesDB."""

import argparse
from pathlib import Path
import shutil
import sys

def parse_args():
    """Parse CLI arguments for the cleanup helper."""
    parser = argparse.ArgumentParser(
        description="Delete ass_<ACC>* directories found under GenomesDB"
    )
    parser.add_argument(
        "-a", "--acc-file",
        required=True,
        help="File with one accession per line"
    )
    parser.add_argument(
        "-g", "--genomesdb",
        default="GenomesDB",
        help="Path to GenomesDB directory (default: ./GenomesDB)"
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Actually delete directories (default is dry-run)"
    )
    return parser.parse_args()

def main():
    """Delete matching directories or report what would be removed."""
    args = parse_args()

    genomesdb = Path(args.genomesdb).resolve()
    if not genomesdb.is_dir():
        sys.exit(f"[ERROR] GenomesDB directory not found: {genomesdb}")

    with open(args.acc_file) as fh:
        accs = [line.strip() for line in fh if line.strip()]

    for acc in accs:
        pattern = f"{acc}*"
        search_pattern = genomesdb / pattern

        print(f"\n[SEARCH] {search_pattern}")

        matches = list(genomesdb.glob(pattern))

        if not matches:
            print(f"[INFO] No directory found for {acc}")
            continue

        for d in matches:
            if not d.is_dir():
                continue

            if args.force:
                print(f"[DELETE] {d.resolve()}")
                shutil.rmtree(d)
            else:
                print(f"[DRY-RUN] Would delete {d.resolve()}")

if __name__ == "__main__":
    main()
