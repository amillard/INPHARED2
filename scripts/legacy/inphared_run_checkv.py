#!/usr/bin/env python3
"""
Identify INPHARED accessions lacking CheckV coverage and optionally run CheckV.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import shutil
from pathlib import Path
from typing import Iterable

import pandas as pd
from Bio import SeqIO

DEFAULT_CHECKV_DATABASE = str(Path("~/Documents/checkv-db-v1.5").expanduser())


CHECKV_COLUMNS = [
    "provirus",
    "proviral_length",
    "viral_genes",
    "host_genes",
    "checkv_quality",
    "miuvig_quality",
    "completeness",
    "completeness_method",
    "contamination",
    "kmer_freq",
    "warnings",
]


def canonical_accession(value: str) -> str:
    """Normalize an accession by dropping any version suffix."""
    return str(value).split(".", 1)[0]


def die(message: str, exit_code: int = 2) -> int:
    """Print a fatal message and return the desired process exit code."""
    print(f"[FATAL] {message}", file=sys.stderr)
    return exit_code


def read_accessions_column(path: Path) -> list[str]:
    """Read canonicalized accessions from a TSV Accession column."""
    df = pd.read_csv(path, sep="\t", dtype={"Accession": str}, low_memory=False)
    if "Accession" not in df.columns:
        raise ValueError(f"Missing Accession column in {path}")
    return df["Accession"].dropna().astype(str).map(canonical_accession).tolist()


def read_previous_checkv_status(path: Path) -> dict[str, bool]:
    """Map accessions to whether the previous table already had CheckV-derived values."""
    df = pd.read_csv(path, sep="\t", dtype={"Accession": str}, low_memory=False)
    if "Accession" not in df.columns:
        raise ValueError(f"Missing Accession column in {path}")

    present_cols = [c for c in CHECKV_COLUMNS if c in df.columns]
    if not present_cols:
        raise ValueError(f"No CheckV columns found in {path}")

    status: dict[str, bool] = {}
    for _, row in df.iterrows():
        acc = canonical_accession(row["Accession"])
        has_checkv = any(pd.notna(row[c]) and str(row[c]).strip() != "" for c in present_cols)
        status[acc] = has_checkv
    return status


def find_fasta_path(genomesdb: Path, accession: str) -> Path | None:
    """Resolve the per-accession FASTA file expected inside GenomesDB."""
    fasta_path = genomesdb / f"{accession}.fasta"
    if fasta_path.exists():
        return fasta_path
    return None


def write_combined_fasta(accessions: Iterable[str], genomesdb: Path, out_fasta: Path) -> tuple[list[str], list[str]]:
    """Build a combined FASTA from per-accession files and report missing accessions."""
    written: list[str] = []
    missing: list[str] = []

    with out_fasta.open("w", encoding="utf-8") as handle:
        for accession in accessions:
            fasta_path = find_fasta_path(genomesdb, accession)
            if fasta_path is None:
                missing.append(accession)
                continue
            for record in SeqIO.parse(str(fasta_path), "fasta"):
                SeqIO.write(record, handle, "fasta")
            written.append(accession)

    return written, missing


def build_checkv_command(
    *,
    input_fasta: Path,
    output_dir: Path,
    database: str | None,
    threads: int,
    remove_tmp: bool,
    checkv_bin: str,
) -> list[str]:
    """Construct the CheckV CLI invocation for the prepared FASTA input."""
    cmd = [checkv_bin, "end_to_end"]
    if database:
        cmd.extend(["-d", database])
    cmd.extend([str(input_fasta), str(output_dir), "-t", str(threads)])
    if remove_tmp:
        cmd.append("--remove_tmp")
    return cmd


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for incremental or full CheckV runs."""
    parser = argparse.ArgumentParser(
        description="Compare a previous CheckV-merged TSV to a current INPHARED accession set and optionally run CheckV on genomes lacking CheckV coverage."
    )
    parser.add_argument(
        "--previous-checkv-tsv",
        default=None,
        help="Previous TSV containing Accession plus CheckV columns, e.g. 17Mar2026_data.checkv_merged.tsv.",
    )
    parser.add_argument(
        "--current-accessions-tsv",
        default=None,
        help="Current INPHARED file containing an Accession column, e.g. a data TSV, accepted accession TSV, or accepted manifest TSV.",
    )
    parser.add_argument(
        "--input-fasta",
        default=None,
        help="Optional FASTA to send directly to CheckV. If set, skips the previous/current accession comparison.",
    )
    parser.add_argument(
        "--genomesdb",
        default="GenomesDB",
        help="Directory containing GenomesDB/<ACC>.fasta files.",
    )
    parser.add_argument(
        "--outdir",
        default="checkv_incremental",
        help="Output directory for the CheckV comparison and optional run.",
    )
    parser.add_argument(
        "--run-checkv",
        action="store_true",
        help="Run checkv end_to_end on the generated FASTA of missing genomes.",
    )
    parser.add_argument(
        "-d",
        "--database",
        default=DEFAULT_CHECKV_DATABASE,
        help=f"Reference database path. Default: {DEFAULT_CHECKV_DATABASE}",
    )
    parser.add_argument(
        "--remove_tmp",
        action="store_true",
        help="Delete intermediate files from the output directory.",
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=12,
        help="Number of threads to use for prodigal-gv and DIAMOND.",
    )
    parser.add_argument(
        "--checkv-bin",
        default="checkv",
        help="CheckV executable to run. Default: checkv",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite generated FASTA/list files and allow rerunning CheckV in an existing output directory.",
    )
    return parser.parse_args()


def main() -> int:
    """Prepare the CheckV FASTA, optionally run CheckV, and report coverage state."""
    args = parse_args()

    genomesdb = Path(args.genomesdb).expanduser()
    outdir = Path(args.outdir).expanduser()
    input_fasta = Path(args.input_fasta).expanduser() if args.input_fasta else None

    if input_fasta is None:
        if not args.previous_checkv_tsv:
            return die("--previous-checkv-tsv is required unless --input-fasta is provided")
        if not args.current_accessions_tsv:
            return die("--current-accessions-tsv is required unless --input-fasta is provided")
        previous_checkv_tsv = Path(args.previous_checkv_tsv).expanduser()
        current_accessions_tsv = Path(args.current_accessions_tsv).expanduser()
        if not previous_checkv_tsv.exists():
            return die(f"--previous-checkv-tsv file not found: {previous_checkv_tsv}")
        if not current_accessions_tsv.exists():
            return die(f"--current-accessions-tsv file not found: {current_accessions_tsv}")
    else:
        if not input_fasta.exists():
            return die(f"--input-fasta file not found: {input_fasta}")

    if input_fasta is None and not genomesdb.exists():
        return die(f"--genomesdb directory not found: {genomesdb}")
    if args.threads < 1:
        return die("--threads must be at least 1")
    if shutil.which(args.checkv_bin) is None:
        return die(f"CheckV executable not found in PATH or not executable: {args.checkv_bin}")

    outdir.mkdir(parents=True, exist_ok=True)

    missing_tsv = outdir / "accessions_missing_checkv.tsv"
    missing_fasta = outdir / "accessions_missing_checkv.fasta"
    missing_genomes_tsv = outdir / "accessions_missing_checkv_with_fasta.tsv"
    missing_missing_tsv = outdir / "accessions_missing_checkv_missing_fasta.tsv"

    if input_fasta is None and not args.force:
        for path in (missing_tsv, missing_fasta, missing_genomes_tsv, missing_missing_tsv):
            if path.exists():
                return die(f"Output file already exists, use --force to overwrite: {path}")

    if input_fasta is None:
        try:
            previous_status = read_previous_checkv_status(previous_checkv_tsv)
            current_accessions = read_accessions_column(current_accessions_tsv)
        except ValueError as ex:
            return die(str(ex))

        current_unique: list[str] = []
        seen = set()
        for acc in current_accessions:
            if acc in seen:
                continue
            seen.add(acc)
            current_unique.append(acc)

        missing_checkv = [
            acc for acc in current_unique
            if (acc not in previous_status) or (previous_status.get(acc) is False)
        ]

        pd.DataFrame({"Accession": missing_checkv}).to_csv(missing_tsv, sep="\t", index=False)
        written, missing_fasta_accessions = write_combined_fasta(missing_checkv, genomesdb, missing_fasta)
        pd.DataFrame({"Accession": written}).to_csv(missing_genomes_tsv, sep="\t", index=False)
        pd.DataFrame({"Accession": missing_fasta_accessions}).to_csv(missing_missing_tsv, sep="\t", index=False)

        print(f"[INFO] Current unique accessions: {len(current_unique)}")
        print(f"[INFO] Accessions lacking prior CheckV coverage: {len(missing_checkv)}")
        print(f"[INFO] Accessions written to CheckV FASTA: {len(written)}")
        print(f"[INFO] Accessions missing GenomesDB FASTA: {len(missing_fasta_accessions)}")
        print(f"[INFO] Wrote accession list: {missing_tsv}")
        print(f"[INFO] Wrote CheckV input FASTA: {missing_fasta}")
        run_input_fasta = missing_fasta
    else:
        run_input_fasta = input_fasta.resolve()
        print(f"[INFO] Using direct CheckV input FASTA: {run_input_fasta}")

    if not args.run_checkv:
        return 0

    query_count = sum(1 for _ in SeqIO.parse(str(run_input_fasta), "fasta"))
    if query_count == 0:
        print("[INFO] No genomes available to send to CheckV. Skipping checkv end_to_end.")
        return 0

    database = str(Path(args.database).expanduser()) if args.database else ""
    if not database:
        database = os.environ.get("CHECKVDB", "")
    if not database:
        return die("No CheckV database provided. Use -d/--database or set CHECKVDB.")
    if not Path(database).expanduser().exists():
        return die(f"CheckV database path not found: {database}")

    checkv_outdir = outdir / "checkv_end_to_end"
    if checkv_outdir.exists() and any(checkv_outdir.iterdir()) and not args.force:
        return die(f"CheckV output directory already exists and is not empty, use --force to rerun: {checkv_outdir}")
    checkv_outdir.mkdir(parents=True, exist_ok=True)

    cmd = build_checkv_command(
        input_fasta=run_input_fasta,
        output_dir=checkv_outdir,
        database=database,
        threads=args.threads,
        remove_tmp=args.remove_tmp,
        checkv_bin=args.checkv_bin,
    )

    print("[INFO] Running CheckV:")
    print(" ".join(cmd))

    result = subprocess.run(cmd, check=False)
    if result.returncode != 0:
        return die(f"CheckV command failed with exit code {result.returncode}", exit_code=result.returncode)

    print(f"[INFO] CheckV completed successfully: {checkv_outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
