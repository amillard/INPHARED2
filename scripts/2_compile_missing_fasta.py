#!/usr/bin/env python3
"""Build a combined FASTA from per-accession files stored in GenomesDB."""

import argparse
import os
import sys
from pathlib import Path

from icecream import ic


def parse_args():
    """Parse CLI arguments for the missing-genome FASTA builder."""
    parser = argparse.ArgumentParser(
        description=(
            "Read a list of accessions from new_genomes_list.txt, find matching "
            "FASTA files in a GenomesDB directory, and concatenate them into "
            "new_Genomes.fasta in the current working directory."
        )
    )
    parser.add_argument(
        "-i",
        "--input",
        default="new_genomes_list.txt",
        help="Input file containing one accession per line (default: new_genomes_list.txt)",
    )
    parser.add_argument(
        "-g",
        "--genomesdb",
        default="~/shared/GenomesDB/GenomesDB/",
        help="Path to GenomesDB directory (default: ~/shared/GenomesDB/GenomesDB/)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="new_Genomes.fasta",
        help="Output multifasta file written to the current working directory "
             "(default: new_Genomes.fasta)",
    )
    parser.add_argument(
        "--suffix",
        default=".fasta",
        help="Suffix to append to each accession when looking for files "
             "(default: .fasta)",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable icecream debug output.",
    )
    return parser.parse_args()


def die(message: str) -> None:
    """Exit with a fatal error for missing inputs or invalid state."""
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(1)


def main():
    """Concatenate matching per-accession FASTAs into one multifasta output."""
    args = parse_args()

    if args.verbose:
        ic.enable()
    else:
        ic.disable()

    input_path = Path(args.input)
    genomesdb_dir = Path(os.path.expanduser(args.genomesdb))
    output_path = Path.cwd() / args.output

    if not input_path.is_file():
        die(f"Input file not found: {input_path}")

    if not genomesdb_dir.is_dir():
        die(f"GenomesDB directory not found: {genomesdb_dir}")

    ic("Input file", str(input_path))
    ic("GenomesDB directory", str(genomesdb_dir))
    ic("Output file", str(output_path))
    ic("Suffix", args.suffix)

    try:
        with input_path.open("r") as handle:
            accessions = [line.strip() for line in handle if line.strip()]
    except Exception as e:
        die(f"Could not read input file '{input_path}': {e}")

    ic("Number of non-empty accessions read", len(accessions))

    found_count = 0
    missing_count = 0
    written_records = 0

    seen = set()

    try:
        with output_path.open("w") as out_handle:
            for accession in accessions:
                if accession in seen:
                    ic("Skipping duplicate accession", accession)
                    continue
                seen.add(accession)

                fasta_path = genomesdb_dir / f"{accession}{args.suffix}"
                ic("Processing accession", accession)
                ic("Expected fasta", str(fasta_path))

                if not fasta_path.is_file():
                    print(f"MISSING: {accession}\t{fasta_path}", file=sys.stderr)
                    missing_count += 1
                    continue

                found_count += 1

                try:
                    with fasta_path.open("r") as fasta_handle:
                        content = fasta_handle.read()
                except Exception as e:
                    print(
                        f"ERROR reading {fasta_path}: {e}",
                        file=sys.stderr,
                    )
                    missing_count += 1
                    found_count -= 1
                    continue

                if not content.strip():
                    print(f"EMPTY: {accession}\t{fasta_path}", file=sys.stderr)
                    continue

                if not content.endswith("\n"):
                    content += "\n"

                out_handle.write(content)
                written_records += 1

    except Exception as e:
        die(f"Could not write output file '{output_path}': {e}")

    print(f"Accessions read: {len(accessions)}")
    print(f"Unique accessions processed: {len(seen)}")
    print(f"FASTA files found and written: {written_records}")
    print(f"Missing FASTA files: {missing_count}")
    print(f"Output multifasta written to: {output_path}")


if __name__ == "__main__":
    main()
