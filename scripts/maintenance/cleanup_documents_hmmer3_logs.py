#!/usr/bin/env python3
"""Delete .log files and files with 'hmmer3' in the name under ~/Documents."""

from __future__ import annotations

import argparse
from pathlib import Path


def should_delete(path: Path) -> bool:
    name = path.name
    return name.endswith(".log") or "hmmer3" in name


def iter_matches(root: Path):
    for path in root.rglob("*"):
        if path.is_file() and should_delete(path):
            yield path


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Delete .log files and files with 'hmmer3' in the filename under ~/GenomesDB"
    )
    parser.add_argument(
        "--root",
        default=str(Path("~/Documents/GenomesDB").expanduser()),
        help="Root directory to scan. Default: ~/Documents/GenomesDB",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="List matching files without deleting them.",
    )
    args = parser.parse_args()

    root = Path(args.root).expanduser().resolve()
    if not root.exists():
        raise SystemExit(f"Root directory does not exist: {root}")
    if not root.is_dir():
        raise SystemExit(f"Root path is not a directory: {root}")

    matches = sorted(iter_matches(root))
    if not matches:
        print("No matching files found.")
        return 0

    for path in matches:
        print(path)
        if not args.dry_run:
            path.unlink()

    action = "Would delete" if args.dry_run else "Deleted"
    print(f"{action} {len(matches)} file(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
