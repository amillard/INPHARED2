#!/usr/bin/env python3
"""Report and optionally export short proteins from a vConTACT2 FASTA file."""

from __future__ import annotations

import argparse
import sys
from contextlib import ExitStack
from pathlib import Path

from Bio import SeqIO


DEFAULT_THRESHOLDS = (75, 70, 65, 60, 55, 50)


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Count proteins strictly shorter than specified amino-acid thresholds "
            "in a vConTACT2 protein FASTA. Optionally write one overlapping FASTA "
            "per threshold."
        )
    )
    parser.add_argument(
        "input_fasta",
        type=Path,
        help="Input protein FASTA, e.g. 3Oct2026_vConTACT2_proteins.faa.",
    )
    parser.add_argument(
        "--thresholds",
        nargs="+",
        type=int,
        default=DEFAULT_THRESHOLDS,
        metavar="AA",
        help="Strict upper length limits in amino acids. Default: 75 70 65 60 55 50.",
    )
    parser.add_argument(
        "--write-separate",
        action="store_true",
        help="Write one FASTA per threshold. Each file contains proteins shorter than that threshold.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory for --write-separate outputs. Default: input FASTA directory.",
    )
    return parser.parse_args()


def main() -> int:
    """Count short proteins and optionally write threshold-specific FASTA files."""
    args = parse_args()
    input_fasta = args.input_fasta.expanduser()
    thresholds = sorted(set(args.thresholds), reverse=True)

    if not input_fasta.is_file():
        print(f"ERROR: input FASTA not found: {input_fasta}", file=sys.stderr)
        return 2
    if any(threshold < 1 for threshold in thresholds):
        print("ERROR: all --thresholds values must be positive integers", file=sys.stderr)
        return 2

    counts = {threshold: 0 for threshold in thresholds}
    total_records = 0
    output_paths: dict[int, Path] = {}

    with ExitStack() as stack:
        output_handles = {}
        if args.write_separate:
            output_dir = (args.output_dir or input_fasta.parent).expanduser()
            output_dir.mkdir(parents=True, exist_ok=True)
            stem = input_fasta.stem
            for threshold in thresholds:
                output_path = output_dir / f"{stem}_under_{threshold}aa.faa"
                output_paths[threshold] = output_path
                output_handles[threshold] = stack.enter_context(
                    output_path.open("w", encoding="utf-8")
                )

        for record in SeqIO.parse(str(input_fasta), "fasta"):
            total_records += 1
            sequence_length = len(record.seq)
            for threshold in thresholds:
                if sequence_length < threshold:
                    counts[threshold] += 1
                    if args.write_separate:
                        SeqIO.write(record, output_handles[threshold], "fasta")

    print(f"Input FASTA: {input_fasta}")
    print(f"Total protein sequences: {total_records}")
    for threshold in thresholds:
        print(f"Sequences under {threshold} aa: {counts[threshold]}")
        if args.write_separate:
            print(f"Wrote {counts[threshold]} sequences: {output_paths[threshold]}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
