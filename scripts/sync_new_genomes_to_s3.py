#!/usr/bin/env python3
"""Upload new INPHARED GenomesDB assets to the central flat S3 prefix.

The public GenomesDB bucket stores files flat (for example ``AB002632.faa``),
whereas the local cache stores them in ``GenomesDB/AB002632/`` directories.
This tool selects accessions in an accepted manifest that are absent from a
previous INPHARED data TSV, then uploads only missing standard assets. It never
deletes remote objects and defaults to a dry run.
"""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
from pathlib import Path


DEFAULT_S3_PREFIX = "s3://millardlab-inphared/GenomesDB/"
REQUIRED_EXTENSIONS = ("fna", "faa", "ffn", "gff")


def canonical_accession(value: str) -> str:
    """Remove an accession version suffix and surrounding whitespace."""
    return value.strip().split(".", 1)[0]


def read_accessions(path: Path) -> list[str]:
    """Read and de-duplicate the required Accession column from a TSV."""
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "Accession" not in reader.fieldnames:
            raise ValueError(f"{path} must contain a tab-delimited Accession column")
        seen: set[str] = set()
        accessions: list[str] = []
        for row in reader:
            accession = canonical_accession(row.get("Accession", ""))
            if accession and accession not in seen:
                seen.add(accession)
                accessions.append(accession)
    return accessions


def list_remote_objects(s3cmd: str, prefix: str) -> set[str]:
    """Return object names already present at an S3 prefix using s3cmd."""
    result = subprocess.run(
        [s3cmd, "ls", prefix],
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"s3cmd could not list {prefix}: {result.stderr.strip() or 'unknown error'}"
        )

    return {
        line.split()[-1].rsplit("/", 1)[-1]
        for line in result.stdout.splitlines()
        if line.strip().startswith("20") and line.split()[-1].startswith("s3://")
    }


def local_standard_files(genomesdb: Path, accession: str) -> tuple[list[Path], list[str]]:
    """Find the standard local annotation assets for one accession."""
    accession_dir = genomesdb / accession
    files: list[Path] = []
    missing: list[str] = []
    for extension in REQUIRED_EXTENSIONS:
        path = accession_dir / f"{accession}.{extension}"
        if path.is_file() and path.stat().st_size > 0:
            files.append(path)
        else:
            missing.append(extension)

    # The downloader accepts either form and prefers gbf, so preserve that
    # convention while requiring exactly one usable GenBank file locally.
    gbf = accession_dir / f"{accession}.gbf"
    gbk = accession_dir / f"{accession}.gbk"
    if gbf.is_file() and gbf.stat().st_size > 0:
        files.append(gbf)
    elif gbk.is_file() and gbk.stat().st_size > 0:
        files.append(gbk)
    else:
        missing.append("gbf-or-gbk")
    return files, missing


def write_report(path: Path, rows: list[tuple[str, str, str]]) -> None:
    """Write accession, filename, and action rows as a TSV audit trail."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("Accession", "File", "Action"))
        writer.writerows(rows)


def parse_args() -> argparse.Namespace:
    """Parse command-line options."""
    parser = argparse.ArgumentParser(
        description=(
            "Upload standard assets for accessions new relative to a previous "
            "INPHARED table. Dry-run is the default; --execute performs uploads."
        )
    )
    parser.add_argument("--accepted-manifest", required=True, type=Path)
    parser.add_argument("--previous-data-tsv", required=True, type=Path)
    parser.add_argument("--genomesdb", required=True, type=Path)
    parser.add_argument("--s3-prefix", default=DEFAULT_S3_PREFIX)
    parser.add_argument("--s3cmd", default="s3cmd", help="s3cmd executable or full path.")
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("s3_genomesdb_sync_report.tsv"),
        help="Audit report path. Default: s3_genomesdb_sync_report.tsv",
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help="Perform uploads. Without this option the script only reports planned actions.",
    )
    parser.add_argument(
        "--overwrite-existing",
        action="store_true",
        help="Also upload files that already exist remotely. Default: leave them unchanged.",
    )
    return parser.parse_args()


def main() -> int:
    """Select new genomes and safely synchronise their standard assets."""
    args = parse_args()
    manifest = args.accepted_manifest.expanduser()
    previous = args.previous_data_tsv.expanduser()
    genomesdb = args.genomesdb.expanduser()
    report = args.report.expanduser()
    prefix = args.s3_prefix.rstrip("/") + "/"

    for label, path in (("accepted manifest", manifest), ("previous data TSV", previous)):
        if not path.is_file():
            print(f"ERROR: {label} not found: {path}", file=sys.stderr)
            return 2
    if not genomesdb.is_dir():
        print(f"ERROR: GenomesDB directory not found: {genomesdb}", file=sys.stderr)
        return 2
    if shutil.which(args.s3cmd) is None:
        print(f"ERROR: s3cmd executable not found: {args.s3cmd}", file=sys.stderr)
        return 2

    try:
        accepted = read_accessions(manifest)
        previous_accessions = set(read_accessions(previous))
        remote_objects = list_remote_objects(args.s3cmd, prefix)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    new_accessions = [acc for acc in accepted if acc not in previous_accessions]
    print(f"Accepted accessions: {len(accepted)}")
    print(f"Accessions in previous data: {len(previous_accessions)}")
    print(f"New accessions selected: {len(new_accessions)}")
    print(f"Remote objects found: {len(remote_objects)}")
    print("Mode: EXECUTE" if args.execute else "Mode: DRY RUN (no uploads)")

    report_rows: list[tuple[str, str, str]] = []
    uploaded = planned = skipped = incomplete = failed = 0
    for accession in new_accessions:
        files, missing = local_standard_files(genomesdb, accession)
        if missing:
            incomplete += 1
            report_rows.append((accession, ",".join(missing), "SKIP_INCOMPLETE_LOCAL_ASSETS"))
            continue

        for local_file in files:
            remote_name = local_file.name
            destination = prefix + remote_name
            if remote_name in remote_objects and not args.overwrite_existing:
                skipped += 1
                report_rows.append((accession, remote_name, "SKIP_REMOTE_EXISTS"))
                continue
            if not args.execute:
                planned += 1
                report_rows.append((accession, remote_name, "WOULD_UPLOAD"))
                continue

            result = subprocess.run([args.s3cmd, "put", str(local_file), destination], check=False)
            if result.returncode == 0:
                uploaded += 1
                report_rows.append((accession, remote_name, "UPLOADED"))
            else:
                failed += 1
                report_rows.append((accession, remote_name, "UPLOAD_FAILED"))

    write_report(report, report_rows)
    print(f"Incomplete local accessions skipped: {incomplete}")
    print(f"Remote files skipped: {skipped}")
    print(f"Files {'uploaded' if args.execute else 'planned'}: {uploaded if args.execute else planned}")
    print(f"Upload failures: {failed}")
    print(f"Report: {report}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
