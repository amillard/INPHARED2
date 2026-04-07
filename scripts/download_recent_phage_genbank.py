#!/usr/bin/env python3
"""Download recent phage GenBank records using the same EDirect filter as INPHARED."""

from __future__ import annotations

import argparse
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from shutil import which
from typing import Callable, Dict, Iterable, List, Optional

from Bio import SeqIO


MIN_LEN = 1417
MAX_LEN = 800000


def setup_debug(verbose: bool) -> Optional[Callable[..., object]]:
    """Return an icecream-compatible logger when verbose output is requested."""
    if not verbose:
        return None
    try:
        from icecream import ic  # type: ignore
        ic.configureOutput(prefix="ic| ")
        return ic
    except Exception:
        def _fallback(*args: object) -> None:
            print("ic|", *args, file=sys.stderr)
        return _fallback


def utc_stamp() -> str:
    """Return the UTC day stamp used in INPHARED output directories."""
    dt = datetime.now(timezone.utc)
    return f"{dt.day}{dt.strftime('%b%Y')}"


def canonical_accession(value: str) -> str:
    """Normalize an accession by dropping any version suffix."""
    return value.split(".", 1)[0].strip()


def chunked(items: List[str], size: int) -> Iterable[List[str]]:
    """Yield fixed-size accession batches for EDirect requests."""
    for i in range(0, len(items), size):
        yield items[i:i + size]


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for downloading a recent phage GenBank snapshot."""
    parser = argparse.ArgumentParser(
        description="Download the last X days of phage GenBank records via EDirect."
    )
    parser.add_argument(
        "--days",
        type=int,
        required=True,
        help="Number of recent days to pass to esearch -days.",
    )
    parser.add_argument(
        "--outdir",
        default=".",
        help="Output directory. Default: current directory.",
    )
    parser.add_argument(
        "--merge-gb",
        default=None,
        help="Optional existing GenBank file to merge with the downloaded records.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite output files if they already exist.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Show resolved inputs and exact commands via icecream-style debug output.",
    )
    return parser.parse_args()


def fetch_recent_genbank(
    out_gb: Path,
    *,
    days: int,
    esearch: str,
    efilter: str,
    efetch: str,
    ic: Optional[Callable[..., object]] = None,
) -> None:
    """Run the EDirect query used to fetch the recent-phage GenBank set."""
    slen = f"{MIN_LEN}:{MAX_LEN} [SLEN]"
    query = '"gbdiv_PHG"[prop]'
    pipeline = (
        f'{esearch} -db nucleotide -query "{query}" -days {days} | '
        f'{efilter} -query "{slen}" | '
        f'{efetch} -format gb'
    )
    cmd = [
        "bash",
        "-lc",
        pipeline,
    ]
    if ic:
        ic("download_command", cmd)
        ic("download_output", str(out_gb))
    with out_gb.open("wb") as handle:
        proc = subprocess.run(cmd, stdout=handle, stderr=subprocess.PIPE, text=True)
    stderr = proc.stderr.strip()
    if (
        "Empty result - nothing to do" in stderr
        and "WebEnv value not found in efetch input" in stderr
    ):
        return
    if proc.returncode != 0:
        raise RuntimeError(f"EDirect pipeline failed: {stderr}")


def merge_genbank_files(
    existing_gb: Path,
    recent_gb: Path,
    merged_gb: Path,
    *,
    ic: Optional[Callable[..., object]] = None,
) -> Dict[str, int]:
    """Merge older and newer GenBank files while de-duplicating by accession."""
    seen = set()
    written = 0
    duplicates = 0

    if ic:
        ic("merge_existing_gb", str(existing_gb))
        ic("merge_recent_gb", str(recent_gb))
        ic("merge_output_gb", str(merged_gb))

    with merged_gb.open("w", encoding="utf-8") as out_handle:
        for source in (existing_gb, recent_gb):
            for record in SeqIO.parse(str(source), "genbank"):
                acc = canonical_accession(record.id)
                if acc in seen:
                    duplicates += 1
                    continue
                seen.add(acc)
                SeqIO.write(record, out_handle, "genbank")
                written += 1

    return {"written": written, "duplicates": duplicates}


def main() -> None:
    """Download the recent GenBank set and optionally merge it with an older file."""
    args = parse_args()
    ic = setup_debug(args.verbose)
    if args.days < 1:
        raise SystemExit("--days must be >= 1")

    for tool in ("esearch", "efilter", "efetch"):
        if not which(tool):
            raise SystemExit(f"Required EDirect tool not found in PATH: {tool}")

    esearch = which("esearch") or "esearch"
    efilter = which("efilter") or "efilter"
    efetch = which("efetch") or "efetch"

    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    stamp = utc_stamp()
    recent_gb = outdir / f"{stamp}_{args.days}days.gb"
    if recent_gb.exists() and not args.force:
        raise SystemExit(f"Output already exists: {recent_gb} (use --force to overwrite)")

    if ic:
        ic("days", args.days)
        ic("outdir", str(outdir))
        ic("esearch", esearch)
        ic("efilter", efilter)
        ic("efetch", efetch)
        ic("recent_gb", str(recent_gb))

    fetch_recent_genbank(
        recent_gb,
        days=args.days,
        esearch=esearch,
        efilter=efilter,
        efetch=efetch,
        ic=ic,
    )
    print(f"[INFO] Wrote recent GenBank: {recent_gb}")

    if not args.merge_gb:
        return

    merge_src = Path(args.merge_gb).expanduser().resolve()
    if not merge_src.exists():
        raise SystemExit(f"--merge-gb file not found: {merge_src}")

    merged_name = f"{stamp}_{args.days}days_merged_with_{merge_src.stem}.gb"
    merged_gb = outdir / merged_name
    if merged_gb.exists() and not args.force:
        raise SystemExit(f"Merged output already exists: {merged_gb} (use --force to overwrite)")

    stats = merge_genbank_files(merge_src, recent_gb, merged_gb, ic=ic)
    print(f"[INFO] Wrote merged GenBank: {merged_gb}")
    print(f"[INFO] Unique records written: {stats['written']}; duplicates skipped: {stats['duplicates']}")


if __name__ == "__main__":
    main()
