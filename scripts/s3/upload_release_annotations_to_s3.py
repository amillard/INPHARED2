#!/usr/bin/env python3
"""Publish versioned INPHARED release annotations and MASH sketches to S3.

The per-accession genome assets belong in ``s3://millardlab-inphared/GenomesDB/``.
This separate uploader handles release-level material such as iTOL and vConTACT2
annotations, data tables, tool summaries, and the MASH sketch. It never deletes
remote objects and defaults to dry-run mode.
"""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Iterable


DEFAULT_S3_ROOT = "s3://millardlab-inphared/releases"
DEFAULT_PUBLIC_ROOT = "https://s3.climb.ac.uk/millardlab-inphared/releases"


def parse_args() -> argparse.Namespace:
    """Parse uploader arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Upload release-level INPHARED annotations and MASH sketches to a "
            "versioned S3 prefix. Dry-run is the default; --execute uploads files."
        )
    )
    parser.add_argument("--release-dir", required=True, type=Path)
    parser.add_argument("--date-stamp", required=True, help="Release date, e.g. 29Nov2026.")
    parser.add_argument(
        "--s3-prefix",
        default=None,
        help="Destination prefix. Default: s3://millardlab-inphared/releases/<DATE>/",
    )
    parser.add_argument(
        "--public-root",
        default=DEFAULT_PUBLIC_ROOT,
        help="Public HTTP root used in the audit report.",
    )
    parser.add_argument("--s3cmd", default="s3cmd", help="s3cmd executable or full path.")
    parser.add_argument(
        "--report",
        type=Path,
        default=None,
        help="TSV audit report. Default: <release-dir>/s3_release_upload_report.tsv",
    )
    parser.add_argument("--execute", action="store_true", help="Perform uploads.")
    parser.add_argument(
        "--public",
        action="store_true",
        help="Pass --acl-public to s3cmd so the uploaded objects can be downloaded publicly.",
    )
    parser.add_argument(
        "--overwrite-existing",
        action="store_true",
        help="Upload files even when the exact remote object already exists.",
    )
    parser.add_argument(
        "--include-genomes",
        action="store_true",
        help="Also upload combined genome FASTAs. Omitted by default because they are large.",
    )
    parser.add_argument(
        "--include-proteins",
        action="store_true",
        help="Also upload the vConTACT2 protein FASTA. Omitted by default because it is large.",
    )
    return parser.parse_args()


def selected_release_files(release_dir: Path, date: str, *, include_genomes: bool, include_proteins: bool) -> list[Path]:
    """Return the standard public annotation files available for one release."""
    names = (
        f"{date}_data.tsv",
        f"{date}_data_excluding_refseq.tsv",
        f"{date}_millardlab_website_table.txt",
        f"{date}_genomes.fa.msh",
    )
    files = [release_dir / name for name in names]
    patterns = (
        f"{date}_itol_*.txt",
        f"{date}_vConTACT2_*_annotations.tsv",
        f"{date}_vConTACT2_gene_to_genome.csv",
        "checkv_end_to_end/quality_summary.tsv",
        "taxmyphage_results/Summary_taxonomy.tsv",
        "phageleads_results/**/*.tsv",
        "phatyp_results/**/*.tsv",
    )
    for pattern in patterns:
        files.extend(release_dir.glob(pattern))

    if include_genomes:
        files.extend(
            [
                release_dir / f"{date}_genomes.fa",
                release_dir / f"{date}_genomes_excluding_refseq.fa",
            ]
        )
    if include_proteins:
        files.append(release_dir / f"{date}_vConTACT2_proteins.faa")

    # Sort and de-duplicate after glob expansion, retaining only real files.
    return sorted({path for path in files if path.is_file() and path.stat().st_size > 0})


def remote_object_paths(s3cmd: str, prefix: str) -> set[str]:
    """List existing relative object paths at a versioned release prefix."""
    result = subprocess.run(
        [s3cmd, "ls", "--recursive", prefix],
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"s3cmd could not list {prefix}: {result.stderr.strip() or 'unknown error'}"
        )
    prefix_without_scheme = prefix.removeprefix("s3://")
    objects: set[str] = set()
    for line in result.stdout.splitlines():
        fields = line.split()
        if not fields or not fields[-1].startswith("s3://"):
            continue
        uri_without_scheme = fields[-1].removeprefix("s3://")
        if uri_without_scheme.startswith(prefix_without_scheme):
            objects.add(uri_without_scheme.removeprefix(prefix_without_scheme))
    return objects


def write_report(path: Path, rows: Iterable[tuple[str, str, str, str]]) -> None:
    """Write an upload audit report with S3 and public URLs."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("Local file", "S3 URI", "Public URL", "Action"))
        writer.writerows(rows)


def main() -> int:
    """Upload selected release artifacts, or report the planned actions."""
    args = parse_args()
    release_dir = args.release_dir.expanduser().resolve()
    if not release_dir.is_dir():
        print(f"ERROR: release directory not found: {release_dir}", file=sys.stderr)
        return 2
    if shutil.which(args.s3cmd) is None:
        print(f"ERROR: s3cmd executable not found: {args.s3cmd}", file=sys.stderr)
        return 2

    prefix = (args.s3_prefix or f"{DEFAULT_S3_ROOT}/{args.date_stamp}").rstrip("/") + "/"
    public_prefix = f"{args.public_root.rstrip('/')}/{args.date_stamp}/"
    report = (args.report or release_dir / "s3_release_upload_report.tsv").expanduser()
    files = selected_release_files(
        release_dir,
        args.date_stamp,
        include_genomes=args.include_genomes,
        include_proteins=args.include_proteins,
    )
    if not files:
        print(f"ERROR: no standard release files found in {release_dir}", file=sys.stderr)
        return 2

    try:
        existing = remote_object_paths(args.s3cmd, prefix)
    except RuntimeError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    print(f"Release directory: {release_dir}")
    print(f"S3 destination: {prefix}")
    print(f"Public URL root: {public_prefix}")
    print(f"Files selected: {len(files)}")
    print("Mode: EXECUTE" if args.execute else "Mode: DRY RUN (no uploads)")

    rows: list[tuple[str, str, str, str]] = []
    uploaded = planned = skipped = failed = 0
    for local_file in files:
        relative_path = local_file.relative_to(release_dir).as_posix()
        s3_uri = prefix + relative_path
        public_url = public_prefix + relative_path
        if relative_path in existing and not args.overwrite_existing:
            skipped += 1
            rows.append((relative_path, s3_uri, public_url, "SKIP_REMOTE_EXISTS"))
            continue
        if not args.execute:
            planned += 1
            rows.append((relative_path, s3_uri, public_url, "WOULD_UPLOAD"))
            continue

        command = [args.s3cmd, "put"]
        if args.public:
            command.append("--acl-public")
        command.extend([str(local_file), s3_uri])
        result = subprocess.run(command, check=False)
        if result.returncode == 0:
            uploaded += 1
            rows.append((relative_path, s3_uri, public_url, "UPLOADED"))
        else:
            failed += 1
            rows.append((relative_path, s3_uri, public_url, "UPLOAD_FAILED"))

    write_report(report, rows)
    print(f"Files skipped because they already exist: {skipped}")
    print(f"Files {'uploaded' if args.execute else 'planned'}: {uploaded if args.execute else planned}")
    print(f"Upload failures: {failed}")
    print(f"Audit report: {report}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
