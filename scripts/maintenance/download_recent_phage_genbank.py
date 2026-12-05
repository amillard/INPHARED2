#!/usr/bin/env python3
"""Download recent phage GenBank records using the same EDirect filter as INPHARED."""

from __future__ import annotations

import argparse
import io
import re
import subprocess
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path
from shutil import which
from typing import Callable, Dict, Iterable, List, Optional

from Bio import BiopythonParserWarning, SeqIO


MIN_LEN = 1417
MAX_LEN = 800000
ACCESSION_LINE = re.compile(r"^ACCESSION\s+(\S+)", re.MULTILINE)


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


def iter_genbank_blocks(path: Path) -> Iterable[str]:
    """Yield raw GenBank records split on LOCUS lines.

    EDirect occasionally returns a truncated record in an otherwise successful
    bulk transfer.  Splitting before parsing lets us keep the good records and
    identify exactly which accession needs to be re-fetched.
    """
    block: List[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("LOCUS") and block:
                yield "".join(block)
                block = []
            if line.startswith("LOCUS") or block:
                block.append(line)
    if block:
        yield "".join(block)


def accession_from_block(block: str) -> str:
    """Extract the primary accession from a raw GenBank record block."""
    match = ACCESSION_LINE.search(block)
    if not match:
        raise ValueError("GenBank record has no ACCESSION line")
    return canonical_accession(match.group(1))


def validate_genbank_block(block: str) -> None:
    """Raise ValueError when a GenBank block is incomplete or unparsable."""
    if not block.rstrip().endswith("//"):
        raise ValueError("record is missing its // terminator")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", BiopythonParserWarning)
        try:
            record = SeqIO.read(io.StringIO(block), "genbank")
            # Force sequence materialisation so truncated ORIGIN sections are
            # detected by Biopython rather than deferred until later use.
            len(record.seq)
        except Exception as exc:
            raise ValueError(str(exc)) from exc
    parser_warnings = [str(item.message) for item in caught if issubclass(item.category, BiopythonParserWarning)]
    if parser_warnings:
        raise ValueError("; ".join(parser_warnings))


def fetch_accession_genbank(accession: str, *, efetch: str) -> str:
    """Fetch one accession directly so a corrupt bulk record can be repaired."""
    result = subprocess.run(
        [efetch, "-db", "nucleotide", "-id", accession, "-format", "gb"],
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(f"Could not re-fetch {accession}: {result.stderr.strip()}")
    if not result.stdout.strip():
        raise RuntimeError(f"Could not re-fetch {accession}: NCBI returned no data")
    return result.stdout


def repair_and_validate_genbank(path: Path, *, efetch: str) -> Dict[str, int]:
    """Validate a bulk download and replace only records that fail validation."""
    repaired_path = path.with_suffix(path.suffix + ".validated.tmp")
    total = 0
    repaired = 0
    with repaired_path.open("w", encoding="utf-8") as out_handle:
        for block in iter_genbank_blocks(path):
            total += 1
            accession = accession_from_block(block)
            try:
                validate_genbank_block(block)
            except ValueError as exc:
                print(f"[WARNING] Re-fetching invalid bulk record {accession}: {exc}", file=sys.stderr)
                block = fetch_accession_genbank(accession, efetch=efetch)
                validate_genbank_block(block)
                repaired += 1
            out_handle.write(block.rstrip() + "\n")

    if total == 0:
        repaired_path.unlink(missing_ok=True)
        raise RuntimeError("Bulk download contains no GenBank records")

    # Re-parse the assembled result as a final integrity gate before replacing
    # the bulk file users will pass to the pipeline.
    for block in iter_genbank_blocks(repaired_path):
        validate_genbank_block(block)
    repaired_path.replace(path)
    return {"records": total, "repaired": repaired}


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
    stats = repair_and_validate_genbank(recent_gb, efetch=efetch)
    print(
        f"[INFO] Wrote validated recent GenBank: {recent_gb} "
        f"({stats['records']} records; {stats['repaired']} re-fetched)"
    )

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
