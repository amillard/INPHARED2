#!/usr/bin/env python3

import argparse
import csv
import re
import subprocess
import sys
from pathlib import Path


DEFAULT_S3_URL = "https://s3.climb.ac.uk/millardlab-inphared/GenomesDB"

ACCESSION_RE = re.compile(r"^[A-Za-z]{1,6}_?\d+(?:\.\d+)?$")


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Update a local GenomesDB directory from the central public INPHARED2 "
            "repository stored on CLIMB S3. The script reads the 'Accession' column "
            "from a multi-column TSV or CSV file, compares those accessions against "
            "the accession-named directories already present in the local GenomesDB, "
            "and identifies accessions that are missing locally. For each missing "
            "accession, the corresponding genome files are copied from the central "
            "remote location:\n\n"
            "  https://s3.climb.ac.uk/millardlab-inphared/GenomesDB/\n\n"
            "The remote repository is flat, for example:\n"
            "  AB002632.fna\n"
            "  AB002632.faa\n"
            "  AB002632.ffn\n"
            "  AB002632.gff\n"
            "  AB002632.gbf or AB002632.gbk\n\n"
            "Downloaded files are organised locally into an accession-specific "
            "directory, for example:\n"
            "  GenomesDB/AB002632/AB002632.fna\n"
            "  GenomesDB/AB002632/AB002632.faa\n\n"
            "Existing accession directories are not re-downloaded."
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )

    parser.add_argument(
        "-i",
        "--input",
        required=True,
        type=Path,
        help=(
            "Multi-column TSV or CSV file containing an 'Accession' column.\n"
            "The values in this column define the set of accessions expected to be "
            "available in the central INPHARED2 repository."
        ),
    )

    parser.add_argument(
        "-d",
        "--genomes-db",
        required=True,
        type=Path,
        help=(
            "Path to the local GenomesDB directory.\n"
            "Each accession should be stored in its own subdirectory.\n"
            "Missing accession directories will be created automatically."
        ),
    )

    parser.add_argument(
        "--s3-url",
        default=DEFAULT_S3_URL,
        help=(
            "Base HTTP URL containing the flat central GenomesDB files "
            f"(default: {DEFAULT_S3_URL})"
        ),
    )

    parser.add_argument(
        "-o",
        "--output",
        default="download_report.tsv",
        type=Path,
        help="Download report TSV (default: download_report.tsv).",
    )

    parser.add_argument(
        "--dry-run",
        action="store_true",
        help=(
            "Identify accessions missing from the local GenomesDB, "
            "but do not create directories or copy any remote files."
        ),
    )

    return parser.parse_args()


def normalise_header(header):
    """
    Normalise a column header for matching.

    This removes leading/trailing whitespace, including non-breaking
    spaces, and compares headers case-insensitively.
    """
    if header is None:
        return ""

    return header.replace("\u00a0", " ").strip().lower()


def read_accessions(input_file):
    """
    Read accessions from a multi-column TSV or CSV file.

    The column named 'Accession' is located automatically.
    Leading/trailing whitespace and non-breaking spaces in the header
    are ignored.

    Duplicate accessions are removed while preserving input order.
    Empty accession values are ignored.
    """
    accessions = []

    with open(input_file, "r", newline="", encoding="utf-8-sig") as handle:
        sample = handle.read(8192)
        handle.seek(0)

        try:
            dialect = csv.Sniffer().sniff(sample, delimiters="\t,")
        except csv.Error:
            dialect = csv.excel_tab

        reader = csv.DictReader(handle, dialect=dialect)

        if reader.fieldnames is None:
            sys.exit(
                f"ERROR: input file has no header row: {input_file}"
            )

        accession_column = None

        for field in reader.fieldnames:
            if normalise_header(field) == "accession":
                accession_column = field
                break

        if accession_column is None:
            available = ", ".join(
                repr(field) for field in reader.fieldnames
            )

            sys.exit(
                "ERROR: could not find a column called 'Accession' "
                f"in {input_file}.\n"
                f"Available columns: {available}"
            )

        print(f"Using accession column: {accession_column!r}")

        for row in reader:
            accession = row.get(accession_column, "")

            if accession is None:
                continue

            accession = accession.strip()

            if not accession:
                continue

            accessions.append(accession)

    return list(dict.fromkeys(accessions))


def get_local_accessions(genomes_db):
    """
    Get accession names from immediate subdirectories of GenomesDB.
    """
    accessions = set()

    for path in genomes_db.iterdir():

        if not path.is_dir():
            continue

        name = path.name

        if ACCESSION_RE.match(name):
            accessions.add(name)
        else:
            print(
                f"WARNING: ignoring directory that does not look "
                f"like an accession: {name}",
                file=sys.stderr,
            )

    return accessions


def wget_file(url, output_file):
    """
    Download one file using wget.

    Returns True if the download succeeded.
    Removes incomplete/empty output if wget fails.
    """
    command = [
        "wget",
        "-q",
        "--show-progress",
        "-O",
        str(output_file),
        url,
    ]

    result = subprocess.run(command)

    if result.returncode == 0:
        return True

    if output_file.exists():
        output_file.unlink()

    return False


def download_standard_file(
    accession,
    extension,
    accession_dir,
    base_url,
):
    """
    Download one standard file from the flat remote GenomesDB directory.

    Example remote:
        .../GenomesDB/AB002632.fna

    Example local:
        GenomesDB/AB002632/AB002632.fna
    """

    filename = f"{accession}.{extension}"

    url = f"{base_url}/{filename}"

    output_file = accession_dir / filename

    print(f"  Downloading {filename}")

    if wget_file(url, output_file):
        print("    OK")
        return "DOWNLOADED"

    print("    NOT FOUND")

    return "MISSING"


def download_genbank(
    accession,
    accession_dir,
    base_url,
):
    """
    Download the GenBank file.

    Try .gbf first.
    If .gbf is absent, try .gbk.
    """

    for extension in ["gbf", "gbk"]:

        filename = f"{accession}.{extension}"

        url = f"{base_url}/{filename}"

        output_file = accession_dir / filename

        print(f"  Trying {filename}")

        if wget_file(url, output_file):
            print(f"    OK: {filename}")
            return filename

    print("    Neither .gbf nor .gbk found")

    return "MISSING"


def main():

    args = parse_args()

    # --------------------------------------------------
    # Check input
    # --------------------------------------------------

    if not args.input.exists():
        sys.exit(
            f"ERROR: input file does not exist: {args.input}"
        )

    if not args.genomes_db.exists():
        sys.exit(
            f"ERROR: GenomesDB directory does not exist: "
            f"{args.genomes_db}"
        )

    if not args.genomes_db.is_dir():
        sys.exit(
            f"ERROR: --genomes-db is not a directory: "
            f"{args.genomes_db}"
        )

    base_url = args.s3_url.rstrip("/")

    # --------------------------------------------------
    # Read input accessions
    # --------------------------------------------------

    requested = read_accessions(args.input)

    print(f"Accessions in input file: {len(requested)}")

    # --------------------------------------------------
    # Find existing GenomesDB directories
    # --------------------------------------------------

    local = get_local_accessions(args.genomes_db)

    print(
        f"Accession directories already in GenomesDB: "
        f"{len(local)}"
    )

    # --------------------------------------------------
    # Work out which accessions are new
    # --------------------------------------------------

    existing_accessions = [
        accession
        for accession in requested
        if accession in local
    ]

    new_accessions = [
        accession
        for accession in requested
        if accession not in local
    ]

    print(
        f"Already present locally: "
        f"{len(existing_accessions)}"
    )

    print(
        f"New accessions to download: "
        f"{len(new_accessions)}"
    )

    if not new_accessions:
        print("\nNothing new to download.")
        return

    print("\nNew accessions:")

    for accession in new_accessions:
        print(accession)

    # --------------------------------------------------
    # Dry run
    # --------------------------------------------------

    if args.dry_run:
        print("\nDRY RUN: no directories or files created.")
        return

    # --------------------------------------------------
    # Download files
    # --------------------------------------------------

    report_rows = []

    required_extensions = [
        "faa",
        "ffn",
        "fna",
        "gff",
    ]

    for count, accession in enumerate(
        new_accessions,
        start=1,
    ):

        print()
        print("=" * 70)

        print(
            f"[{count}/{len(new_accessions)}] "
            f"{accession}"
        )

        print("=" * 70)

        # ----------------------------------------------
        # Create accession directory locally
        # ----------------------------------------------

        accession_dir = args.genomes_db / accession

        accession_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        results = {}

        # ----------------------------------------------
        # Download FAA, FFN, FNA and GFF
        # ----------------------------------------------

        for extension in required_extensions:

            results[extension] = download_standard_file(
                accession=accession,
                extension=extension,
                accession_dir=accession_dir,
                base_url=base_url,
            )

        # ----------------------------------------------
        # Download GBF or GBK
        # ----------------------------------------------

        results["genbank"] = download_genbank(
            accession=accession,
            accession_dir=accession_dir,
            base_url=base_url,
        )

        # ----------------------------------------------
        # Work out status
        # ----------------------------------------------

        missing = [
            key
            for key, value in results.items()
            if value == "MISSING"
        ]

        if missing:
            overall_status = "INCOMPLETE"
        else:
            overall_status = "COMPLETE"

        report_rows.append(
            {
                "accession": accession,
                "faa": results["faa"],
                "ffn": results["ffn"],
                "fna": results["fna"],
                "gff": results["gff"],
                "genbank": results["genbank"],
                "status": overall_status,
            }
        )

    # --------------------------------------------------
    # Write report
    # --------------------------------------------------

    with open(args.output, "w") as out:

        out.write(
            "accession\t"
            "faa\t"
            "ffn\t"
            "fna\t"
            "gff\t"
            "genbank\t"
            "status\n"
        )

        for row in report_rows:

            out.write(
                f"{row['accession']}\t"
                f"{row['faa']}\t"
                f"{row['ffn']}\t"
                f"{row['fna']}\t"
                f"{row['gff']}\t"
                f"{row['genbank']}\t"
                f"{row['status']}\n"
            )

    # --------------------------------------------------
    # Finish
    # --------------------------------------------------

    complete = sum(
        1
        for row in report_rows
        if row["status"] == "COMPLETE"
    )

    incomplete = sum(
        1
        for row in report_rows
        if row["status"] == "INCOMPLETE"
    )

    print()
    print("=" * 70)
    print("Finished")
    print("=" * 70)

    print(f"Downloaded accessions: {len(report_rows)}")
    print(f"Complete:             {complete}")
    print(f"Incomplete:           {incomplete}")
    print(f"Report:               {args.output}")


if __name__ == "__main__":
    main()
