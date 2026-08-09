#!/usr/bin/env python3
"""
Identify INPHARED accessions lacking TaxMyPhage coverage and optionally run TaxMyPhage.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import shutil
from pathlib import Path
from typing import Iterable

import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from inphared.pipeline import merge_taxmyphage_summary_into_tsv


ACCESSION_CANDIDATE_COLUMNS = [
    "Accession",
    "accession",
    "contig_id",
    "contig",
    "contig_name",
    "name",
    "sequence_id",
    "seq_name",
]


def canonical_accession(value: str) -> str:
    """Normalize an accession by dropping any version suffix."""
    return str(value).split(".", 1)[0]


def die(message: str, exit_code: int = 2) -> int:
    """Print a fatal message and return the desired process exit code."""
    print(f"[FATAL] {message}", file=sys.stderr)
    return exit_code


def detect_accession_column(df: pd.DataFrame) -> str:
    """Pick the most likely accession-like column from a heterogeneous table."""
    for column in ACCESSION_CANDIDATE_COLUMNS:
        if column in df.columns:
            return column
    raise ValueError(
        "Could not detect an accession/contig column. Tried: "
        + ", ".join(ACCESSION_CANDIDATE_COLUMNS)
    )


def read_accessions_from_table(path: Path) -> list[str]:
    """Read canonicalized accessions from a TSV-like table."""
    df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    column = detect_accession_column(df)
    return df[column].dropna().astype(str).map(canonical_accession).tolist()


def read_accessions_from_list_file(path: Path) -> list[str]:
    """Read canonicalized accessions from a plain text list file."""
    values: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            values.append(canonical_accession(line.split()[0]))
    return values


def read_previous_taxmyphage_accessions(path: Path) -> list[str]:
    """Return accessions that already have TaxMyPhage output in a previous table."""
    suffix = path.suffix.lower()
    if suffix in {".tsv", ".txt", ".csv"}:
        try:
            if suffix == ".csv":
                df = pd.read_csv(path, sep=",", dtype=str, low_memory=False)
                column = detect_accession_column(df)
                return df[column].dropna().astype(str).map(canonical_accession).tolist()
            return read_accessions_from_table(path)
        except Exception:
            return read_accessions_from_list_file(path)
    return read_accessions_from_list_file(path)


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


def build_taxmyphage_command(
    *,
    taxmyphage_bin: str,
    input_fasta: Path,
    threads: int,
    no_figures: bool,
) -> list[str]:
    """Construct the TaxMyPhage CLI invocation for the prepared FASTA input."""
    cmd = [taxmyphage_bin, "run"]
    if no_figures:
        cmd.append("--no-figures")
    cmd.extend(["-i", str(input_fasta), "-t", str(threads)])
    return cmd


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for incremental or full TaxMyPhage runs."""
    parser = argparse.ArgumentParser(
        description="Compare previous TaxMyPhage coverage to a current INPHARED accession set and optionally run TaxMyPhage on missing genomes."
    )
    parser.add_argument(
        "--previous-taxmyphage",
        default=None,
        help="Path to a previous TaxMyPhage result table or accession list.",
    )
    parser.add_argument(
        "--current-accessions-tsv",
        default=None,
        help="Current INPHARED file containing an accession column, e.g. a data TSV, accepted accession TSV, or accepted manifest TSV.",
    )
    parser.add_argument(
        "--input-fasta",
        default=None,
        help="Optional FASTA to send directly to TaxMyPhage. If set, skips the previous/current accession comparison.",
    )
    parser.add_argument(
        "--merge-data-tsv",
        default=None,
        help="Optional INPHARED data TSV to merge TaxMyPhage summary into as taxmyphage_* columns.",
    )
    parser.add_argument(
        "--genomesdb",
        default="GenomesDB",
        help="Directory containing GenomesDB/<ACC>.fasta files.",
    )
    parser.add_argument(
        "--outdir",
        default="taxmyphage_incremental",
        help="Output directory for the TaxMyPhage comparison and optional run.",
    )
    parser.add_argument(
        "--run-taxmyphage",
        action="store_true",
        help="Run TaxMyPhage on the generated FASTA of missing genomes.",
    )
    parser.add_argument(
        "--taxmyphage-bin",
        default="taxmyphage",
        help="Path to TaxMyPhage executable. Default: taxmyphage",
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=12,
        help="Number of threads to pass to TaxMyPhage.",
    )
    parser.add_argument(
        "--no-figures",
        action="store_true",
        help="Pass --no-figures to TaxMyPhage.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite generated FASTA/list files and allow rerunning TaxMyPhage in an existing output directory.",
    )
    return parser.parse_args()


def main() -> int:
    """Prepare the TaxMyPhage FASTA, optionally run the tool, and merge the summary."""
    args = parse_args()

    genomesdb = Path(args.genomesdb).expanduser()
    outdir = Path(args.outdir).expanduser()
    input_fasta = Path(args.input_fasta).expanduser() if args.input_fasta else None
    merge_data_tsv = Path(args.merge_data_tsv).expanduser() if args.merge_data_tsv else None

    if input_fasta is None:
        if not args.previous_taxmyphage:
            return die("--previous-taxmyphage is required unless --input-fasta is provided")
        if not args.current_accessions_tsv:
            return die("--current-accessions-tsv is required unless --input-fasta is provided")
        previous_taxmyphage = Path(args.previous_taxmyphage).expanduser()
        current_accessions_tsv = Path(args.current_accessions_tsv).expanduser()
        if not previous_taxmyphage.exists():
            return die(f"--previous-taxmyphage path not found: {previous_taxmyphage}")
        if not current_accessions_tsv.exists():
            return die(f"--current-accessions-tsv file not found: {current_accessions_tsv}")
    else:
        if not input_fasta.exists():
            return die(f"--input-fasta file not found: {input_fasta}")

    if input_fasta is None and not genomesdb.exists():
        return die(f"--genomesdb directory not found: {genomesdb}")
    if merge_data_tsv is not None and not merge_data_tsv.exists():
        return die(f"--merge-data-tsv file not found: {merge_data_tsv}")
    if args.threads < 1:
        return die("--threads must be at least 1")
    if shutil.which(args.taxmyphage_bin) is None:
        return die(f"TaxMyPhage executable not found in PATH or not executable: {args.taxmyphage_bin}")

    outdir.mkdir(parents=True, exist_ok=True)

    missing_tsv = outdir / "accessions_missing_taxmyphage.tsv"
    missing_fasta = outdir / "accessions_missing_taxmyphage.fasta"
    missing_with_fasta_tsv = outdir / "accessions_missing_taxmyphage_with_fasta.tsv"
    missing_missing_fasta_tsv = outdir / "accessions_missing_taxmyphage_missing_fasta.tsv"

    generated_paths = (missing_tsv, missing_fasta, missing_with_fasta_tsv, missing_missing_fasta_tsv)
    if input_fasta is None and not args.force:
        for path in (missing_tsv, missing_fasta, missing_with_fasta_tsv, missing_missing_fasta_tsv):
            if path.exists():
                return die(f"Output file already exists, use --force to overwrite: {path}")

    if input_fasta is None:
        try:
            previous_accessions = read_previous_taxmyphage_accessions(previous_taxmyphage)
            current_accessions = read_accessions_from_table(current_accessions_tsv)
        except ValueError as ex:
            return die(str(ex))

        previous_set = set(previous_accessions)
        current_unique: list[str] = []
        seen = set()
        for acc in current_accessions:
            if acc in seen:
                continue
            seen.add(acc)
            current_unique.append(acc)

        missing_taxmyphage = [acc for acc in current_unique if acc not in previous_set]
        pd.DataFrame({"Accession": missing_taxmyphage}).to_csv(missing_tsv, sep="\t", index=False)
        written, missing_fasta_accessions = write_combined_fasta(missing_taxmyphage, genomesdb, missing_fasta)
        pd.DataFrame({"Accession": written}).to_csv(missing_with_fasta_tsv, sep="\t", index=False)
        pd.DataFrame({"Accession": missing_fasta_accessions}).to_csv(missing_missing_fasta_tsv, sep="\t", index=False)

        print(f"[INFO] Current unique accessions: {len(current_unique)}")
        print(f"[INFO] Accessions lacking prior TaxMyPhage coverage: {len(missing_taxmyphage)}")
        print(f"[INFO] Accessions written to TaxMyPhage FASTA: {len(written)}")
        print(f"[INFO] Accessions missing GenomesDB FASTA: {len(missing_fasta_accessions)}")
        print(f"[INFO] Wrote accession list: {missing_tsv}")
        print(f"[INFO] Wrote TaxMyPhage input FASTA: {missing_fasta}")
        run_input_fasta = missing_fasta
    else:
        run_input_fasta = input_fasta.resolve()
        print(f"[INFO] Using direct TaxMyPhage input FASTA: {run_input_fasta}")

    if not args.run_taxmyphage:
        return 0

    query_count = sum(1 for _ in SeqIO.parse(str(run_input_fasta), "fasta"))
    if query_count == 0:
        print("[INFO] No genomes available to send to TaxMyPhage. Skipping run.")
        return 0

    taxmyphage_outdir = outdir / "taxmyphage_run"
    if taxmyphage_outdir.exists() and any(taxmyphage_outdir.iterdir()) and not args.force:
        return die(f"TaxMyPhage output directory already exists and is not empty, use --force to rerun: {taxmyphage_outdir}")
    taxmyphage_outdir.mkdir(parents=True, exist_ok=True)

    cmd = build_taxmyphage_command(
        taxmyphage_bin=args.taxmyphage_bin,
        input_fasta=run_input_fasta,
        threads=args.threads,
        no_figures=args.no_figures,
    )

    print("[INFO] Running TaxMyPhage:")
    print(" ".join(cmd))

    result = subprocess.run(cmd, check=False, cwd=taxmyphage_outdir)
    if result.returncode != 0:
        return die(f"TaxMyPhage command failed with exit code {result.returncode}", exit_code=result.returncode)

    print(f"[INFO] TaxMyPhage completed successfully: {taxmyphage_outdir}")

    summary_tsv = taxmyphage_outdir / "Summary_taxonomy.tsv"
    if merge_data_tsv is not None:
        if not summary_tsv.exists():
            return die(f"TaxMyPhage summary TSV not found after run: {summary_tsv}")
        try:
            merge_taxmyphage_summary_into_tsv(data_tsv=merge_data_tsv, summary_tsv=summary_tsv)
        except Exception as ex:
            return die(f"Could not merge TaxMyPhage summary into data TSV: {ex}")
        print(f"[INFO] Merged TaxMyPhage summary into data TSV: {merge_data_tsv}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
