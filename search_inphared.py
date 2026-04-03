#!/usr/bin/env python3

import argparse
import gzip
import sys
from pathlib import Path
from Bio import SeqIO
from icecream import ic


def open_maybe_gzip(path, mode="rt"):
    """
    Open a file that may or may not be gzipped.

    Parameters:
        path (str): file path
        mode (str): read/write mode

    Returns:
        file handle
    """
    path = str(path)

    # Debug: show file being opened
    ic("Opening file", path)

    if path.endswith(".gz"):
        ic("Detected gzip file")
        return gzip.open(path, mode)
    else:
        return open(path, mode)


def load_accessions(accession_file):
    """
    Load accession IDs from a file.

    Assumes:
        - One accession per line
        - Ignores empty lines and comments (#)
        - Takes only first column (splits on whitespace)

    Returns:
        accessions_in_order (list): preserves order
        accession_set (set): for fast lookup
    """
    accessions = []
    seen = set()

    with open_maybe_gzip(accession_file, "rt") as handle:
        for line_num, line in enumerate(handle, start=1):
            line = line.strip()

            # Skip empty or comment lines
            if not line or line.startswith("#"):
                continue

            # Extract first column only
            acc = line.split()[0]

            # Avoid duplicates while preserving order
            if acc not in seen:
                seen.add(acc)
                accessions.append(acc)

            # Debug first few entries
            if line_num <= 5:
                ic("Parsed accession", acc)

    ic("Total unique accessions loaded", len(accessions))

    return accessions, seen


def extract_matching_sequences(fasta_file, accession_set, output_file):
    """
    Parse FASTA file and extract sequences whose IDs match accession_set.

    Matching is done against:
        record.id (i.e. header up to first whitespace)

    Returns:
        found (set): accessions found in FASTA
        written (int): number of sequences written
    """
    found = set()
    written = 0
    total_records = 0

    with open_maybe_gzip(fasta_file, "rt") as in_handle, open(output_file, "w") as out_handle:

        # Iterate through FASTA records one by one (memory efficient)
        for record in SeqIO.parse(in_handle, "fasta"):
            total_records += 1

            record_id = record.id  # only first token of header

            # Debug first few records
            if total_records <= 5:
                ic("FASTA record seen", record_id)

            # Check if record matches accession list
            if record_id in accession_set:
                SeqIO.write(record, out_handle, "fasta")
                found.add(record_id)
                written += 1

                # Debug match
                ic("Match found", record_id)

            # Optional progress indicator every 1M records
            if total_records % 1_000_000 == 0:
                ic("Processed records", total_records)

    ic("Total FASTA records processed", total_records)

    return found, written


def main():
    """
    Main execution:
        1. Parse arguments
        2. Load accession list
        3. Extract matching sequences
        4. Report summary and missing accessions
    """

    parser = argparse.ArgumentParser(
        description="Extract protein sequences from a FASTA file using a list of accessions. For searching INPHARED will work on any *faa file  "
    )

    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input protein FASTA file (.faa, .fasta, optionally .gz)"
    )

    parser.add_argument(
        "-a", "--accessions",
        required=True,
        help="File containing accessions (one per line)"
    )

    parser.add_argument(
        "-o", "--output",
        required=True,
        help="Output FASTA file for matched sequences"
    )

    parser.add_argument(
        "--report-missing",
        help="Optional file to write missing accessions"
    )

    args = parser.parse_args()

    # Debug input arguments
    ic("Arguments", args)

    # Step 1: Load accession list
    accessions_in_order, accession_set = load_accessions(args.accessions)

    if not accession_set:
        print("ERROR: No accessions found in accession file.", file=sys.stderr)
        sys.exit(1)

    # Step 2: Extract sequences from FASTA
    found, written = extract_matching_sequences(
        args.input,
        accession_set,
        args.output
    )

    # Step 3: Identify missing accessions
    missing = [acc for acc in accessions_in_order if acc not in found]

    # Step 4: Print summary stats
    print(f"Accessions requested: {len(accession_set)}", file=sys.stderr)
    print(f"Sequences written:    {written}", file=sys.stderr)
    print(f"Accessions missing:   {len(missing)}", file=sys.stderr)

    ic("Found accessions", len(found))
    ic("Missing accessions", len(missing))

    # Optional: write missing accessions to file
    if args.report_missing:
        ic("Writing missing accessions to file", args.report_missing)
        with open(args.report_missing, "w") as handle:
            for acc in missing:
                handle.write(acc + "\n")


if __name__ == "__main__":
    main()
