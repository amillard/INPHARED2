#!/usr/bin/env python3
"""Compare two accession tables and write the accessions unique to the first."""

import argparse
import os
import sys

import pandas as pd
from icecream import ic


def parse_args():
    """Parse CLI arguments for the accession-difference helper."""
    parser = argparse.ArgumentParser(
        description=(
            "Identify accessions present in file1 but absent from file2, "
            "and write them to new_genomes_list.txt"
        )
    )
    parser.add_argument(
        "-i",
        "--input1",
        required=True,
        help="Original input TSV file containing an 'accession' column.",
    )
    parser.add_argument(
        "-j",
        "--input2",
        required=True,
        help="Comparison input TSV file containing an 'accession' column.",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="new_genomes_list.txt",
        help="Output file name (default: new_genomes_list.txt)",
    )
    parser.add_argument(
        "--accession-column",
        default="Accession",
        help="Name of the accession column in both files (default: accession).",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable icecream debugging output.",
    )
    return parser.parse_args()


def die(message: str) -> None:
    """Exit immediately with a simple fatal error message."""
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(1)


def read_tsv(filepath: str, label: str) -> pd.DataFrame:
    """Read a TSV and fail early with context if it cannot be loaded."""
    try:
        return pd.read_csv(filepath, sep="\t", dtype=str)
    except Exception as e:
        die(f"Could not read {label} file '{filepath}': {e}")


def main():
    """Write accessions found in the first table but absent from the second."""
    args = parse_args()

    if args.verbose:
        ic.enable()
    else:
        ic.disable()

    if not os.path.isfile(args.input1):
        die(f"Input file 1 not found: {args.input1}")

    if not os.path.isfile(args.input2):
        die(f"Input file 2 not found: {args.input2}")

    ic("Reading file1", args.input1)
    df1 = read_tsv(args.input1, "input1")

    ic("Reading file2", args.input2)
    df2 = read_tsv(args.input2, "input2")

    if args.accession_column not in df1.columns:
        die(
            f"Column '{args.accession_column}' not found in file1. "
            f"Available columns: {list(df1.columns)}"
        )

    if args.accession_column not in df2.columns:
        die(
            f"Column '{args.accession_column}' not found in file2. "
            f"Available columns: {list(df2.columns)}"
        )

    df1[args.accession_column] = df1[args.accession_column].astype(str).str.strip()
    df2[args.accession_column] = df2[args.accession_column].astype(str).str.strip()

    set1 = set(df1[args.accession_column].dropna())
    set2 = set(df2[args.accession_column].dropna())

    new_accessions = sorted(set1 - set2)

    ic("Rows in file1", df1.shape[0])
    ic("Rows in file2", df2.shape[0])
    ic("Unique accessions in file1", len(set1))
    ic("Unique accessions in file2", len(set2))
    ic("New accessions found", len(new_accessions))

    try:
        with open(args.output, "w") as out_handle:
            for accession in new_accessions:
                out_handle.write(f"{accession}\n")
    except Exception as e:
        die(f"Could not write output file '{args.output}': {e}")

    print(f"Unique accessions in file1: {len(set1)}")
    print(f"Unique accessions in file2: {len(set2)}")
    print(f"Accessions present in file1 but absent from file2: {len(new_accessions)}")
    print(f"Output written to: {args.output}")


if __name__ == "__main__":
    main()
