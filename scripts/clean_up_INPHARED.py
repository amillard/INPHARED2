#!/usr/bin/env python3
"""Delete selected INPHARED files and directories with root-safety checks."""
import argparse
import sys
import shutil
from pathlib import Path
from typing import List, Tuple


def read_accessions(path: Path) -> List[str]:
    """Read a de-duplicated accession list while preserving the input order."""
    accs: List[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            accs.append(s)
    # de-dupe preserving order
    seen = set()
    out = []
    for a in accs:
        if a not in seen:
            seen.add(a)
            out.append(a)
    return out


def is_within(parent: Path, child: Path) -> bool:
    """Safety check: child must resolve under parent."""
    try:
        p = parent.resolve()
        c = child.resolve()
        return (p == c) or (p in c.parents)
    except Exception:
        return False


def delete_dir(target: Path, root: Path, execute: bool) -> Tuple[str, str]:
    """
    Returns (exists_flag, action)
    action: deleted | dry_run_would_delete | not_found | not_a_dir | refused_outside_root | error:<...>
    """
    if not target.exists():
        return ("0", "not_found")
    if not target.is_dir():
        return ("1", "not_a_dir")
    if not is_within(root, target):
        return ("1", "refused_outside_root")

    if not execute:
        return ("1", "dry_run_would_delete")

    try:
        shutil.rmtree(target)
        return ("1", "deleted")
    except Exception as e:
        return ("1", f"error:{type(e).__name__}")


def delete_file(target: Path, root: Path, execute: bool) -> Tuple[str, str]:
    """
    Returns (exists_flag, action)
    action: deleted | dry_run_would_delete | not_found | not_a_file | refused_outside_root | error:<...>
    """
    if not target.exists():
        return ("0", "not_found")
    if not target.is_file():
        return ("1", "not_a_file")
    if not is_within(root, target):
        return ("1", "refused_outside_root")

    if not execute:
        return ("1", "dry_run_would_delete")

    try:
        target.unlink()
        return ("1", "deleted")
    except Exception as e:
        return ("1", f"error:{type(e).__name__}")


def parse_args():
    """Parse CLI arguments for the cleanup script."""
    ap = argparse.ArgumentParser(
        description="Delete GenomesDB/<accession>/ directory and GenomesDB/<accession>.fasta if present (dry-run by default)."
    )
    ap.add_argument("-i", "--input", required=True, help="Input file: one accession per line")
    ap.add_argument(
        "-g", "--genomesdb", default="GenomesDB",
        help="Path to GenomesDB directory (default: ./GenomesDB)"
    )
    ap.add_argument(
        "-o", "--out", default="-",
        help="Output TSV path (default: stdout)"
    )
    ap.add_argument(
        "--execute", action="store_true",
        help="Actually delete. If not set, script is dry-run and only reports."
    )
    return ap.parse_args()


def main():
    """Apply or preview deletions for accession-specific INPHARED outputs."""
    args = parse_args()

    in_path = Path(args.input)
    genomesdb = Path(args.genomesdb)

    if not in_path.exists():
        print(f"[ERROR] Input file not found: {in_path}", file=sys.stderr)
        sys.exit(2)
    if not genomesdb.exists() or not genomesdb.is_dir():
        print(f"[ERROR] GenomesDB directory not found or not a directory: {genomesdb}", file=sys.stderr)
        sys.exit(2)

    accs = read_accessions(in_path)
    execute = bool(args.execute)

    out_fh = sys.stdout if args.out == "-" else open(args.out, "w", encoding="utf-8")
    try:
        out_fh.write(
            "\t".join([
                "accession",
                "dir_path", "dir_exists", "dir_action",
                "fasta_path", "fasta_exists", "fasta_action"
            ]) + "\n"
        )

        for acc in accs:
            acc_dir = genomesdb / acc
            fasta_file = genomesdb / f"{acc}.fasta"

            dir_exists, dir_action = delete_dir(acc_dir, genomesdb, execute=execute)
            fasta_exists, fasta_action = delete_file(fasta_file, genomesdb, execute=execute)

            out_fh.write(
                "\t".join([
                    acc,
                    str(acc_dir), dir_exists, dir_action,
                    str(fasta_file), fasta_exists, fasta_action
                ]) + "\n"
            )
    finally:
        if out_fh is not sys.stdout:
            out_fh.close()


if __name__ == "__main__":
    main()
