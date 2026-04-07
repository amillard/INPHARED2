#!/usr/bin/env python3
"""
inphared_phrogs_summary.py

Adds end-repeat detection (cheap heuristic):
- Search for the longest prefix of the genome that occurs within the last N bp (default 200).
- Report repeat length and coordinates (1-based) of the match in the tail window.

Also reports:
- PHROGs-annotated CDS count + %
- non-GATC base count (first record sequence)
- hallmark annotation counts: major head protein, tail protein, terminase
- flag genomes missing any of these hallmarks

Example:
  python inphared_phrogs_summary.py --in 4Jan2026_data.tsv.gz --out out.tsv --verbose
"""

import argparse
import csv
import gzip
import re
import sys
from pathlib import Path
from typing import Optional, Tuple

from Bio import SeqIO

try:
    from icecream import ic
except Exception:  # pragma: no cover
    ic = None


PHROG_RE = re.compile(r"\bPHROG(?:s)?\b|phrog", re.IGNORECASE)

MAJOR_HEAD_RE = re.compile(r"\bmajor\s+head\s+protein\b|\bmajor\s+capsid\s+protein\b", re.IGNORECASE)
TAIL_RE = re.compile(r"\btail\s+protein\b|\btail\s+fiber\b|\btail\s+sheath\b|\btail\s+tube\b", re.IGNORECASE)
TERMINASE_RE = re.compile(r"\bterminase\b|\bterminase\s+large\b|\bterl\b", re.IGNORECASE)


def _ic(*args, **kwargs):
    """Best-effort debug print that respects optional icecream availability."""
    if _ic.enabled and ic is not None:
        ic(*args, **kwargs)


_ic.enabled = False


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for the GenBank and PHROGs summary QC script."""
    p = argparse.ArgumentParser(
        description="Summarise PHROGs + hallmark proteins + non-GATC bases + end repeats for accessions listed in a gzipped TSV."
    )
    p.add_argument("--in", dest="infile", required=True, help="Input gzipped TSV with column 'Accession'.")
    p.add_argument(
        "--db-root",
        default=str(Path("~/shared/GenomesDB/DB").expanduser()),
        help="Root directory containing per-accession folders (default: ~/shared/GenomesDB/DB).",
    )
    p.add_argument("--out", default="-", help="Output TSV path (default: stdout). Use '-' for stdout.")
    p.add_argument("--strict", action="store_true", help="Exit non-zero if any accession missing GenBank.")
    p.add_argument("--verbose", action="store_true", help="Verbose debugging via icecream.")
    p.add_argument(
        "--report-missing-hallmarks-only",
        action="store_true",
        help="Only output genomes missing >=1 hallmark (major head, tail, terminase).",
    )

    # End-repeat detection controls
    p.add_argument(
        "--tail-window",
        type=int,
        default=200,
        help="Tail window size (bp) to search for prefix repeats (default: 200).",
    )
    p.add_argument(
        "--min-repeat",
        type=int,
        default=50,
        help="Minimum repeat length (bp) to consider (default: 50).",
    )
    p.add_argument(
        "--max-repeat",
        type=int,
        default=5000,
        help="Maximum repeat length (bp) to attempt (default: 5000).",
    )
    return p.parse_args()


def open_gz_tsv(path: Path) -> Tuple[list, list]:
    """Open a TSV or TSV.GZ and return the rows plus field names."""
    with gzip.open(path, "rt", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("Input appears to have no header row.")
        fieldnames = list(reader.fieldnames)
        rows = list(reader)
    return rows, fieldnames


def find_genbank_file(db_root: Path, acc: str) -> Optional[Path]:
    """Locate the per-accession GenBank file under a GenomesDB-style directory tree."""
    acc_dir = db_root / acc
    _ic("search_acc", acc, "acc_dir", str(acc_dir))

    if not acc_dir.is_dir():
        _ic("acc_dir_missing", str(acc_dir))
        return None

    preferred = [acc_dir / f"{acc}.gbk", acc_dir / f"{acc}.gbf", acc_dir / f"{acc}.gb"]
    for p in preferred:
        _ic("check_file", str(p))
        if p.exists():
            _ic("found_file", str(p))
            return p

    for ext in ("*.gbk", "*.gbf", "*.gb"):
        hits = sorted(acc_dir.glob(ext))
        _ic("glob", ext, "hits_n", len(hits))
        if hits:
            _ic("found_file_fallback", str(hits[0]))
            return hits[0]

    _ic("no_genbank_found_in_dir", str(acc_dir))
    return None


def _qualifier_text(feature) -> str:
    """Collapse common feature qualifiers into one searchable lowercase string."""
    if feature is None or not getattr(feature, "qualifiers", None):
        return ""
    parts = []
    for _, vals in feature.qualifiers.items():
        if isinstance(vals, str):
            vals = [vals]
        for v in vals:
            if v is None:
                continue
            parts.append(str(v))
    return " ".join(parts)


def count_non_gatc(seq: str) -> int:
    """Count characters outside the canonical DNA alphabet used in this report."""
    allowed = set("GATC")
    nbad = 0
    for ch in seq.upper():
        if ch not in allowed:
            nbad += 1
    return nbad


def find_end_repeat_prefix_in_tail(
    seq_str: str,
    tail_window: int = 200,
    min_repeat: int = 50,
    max_repeat: int = 5000,
) -> Tuple[int, Optional[int], Optional[int]]:
    """
    Cheap heuristic for terminal repeats / redundancy:
    Find the longest prefix (starting at position 1) that occurs anywhere within the last `tail_window` bp.

    Returns:
      (repeat_len, match_start_1based, match_end_1based)

    If not found, returns (0, None, None).

    Notes:
      - This is NOT a full TR/DTR caller. It’s a fast “signal” column.
      - We cap the max k to avoid O(n^2) behavior on large genomes.
    """
    n = len(seq_str)
    if n == 0:
        return 0, None, None

    last = seq_str[-tail_window:] if n >= tail_window else seq_str
    offset = n - len(last)  # 0-based offset of `last` in genome

    max_k = min(max_repeat, n)
    max_len = 0
    match_start = match_end = None

    # replicate your logic: grow k until first failure
    # (assumes repeat is contiguous and begins at genome start)
    for k in range(min_repeat, max_k + 1):
        prefix = seq_str[:k]
        idx = last.find(prefix)
        if idx != -1:
            max_len = k
            match_start = offset + idx + 1          # 1-based
            match_end = match_start + k - 1         # 1-based
        else:
            break

    if max_len == 0:
        return 0, None, None
    return max_len, match_start, match_end


def summarise_genbank(
    gb_path: Path,
    tail_window: int,
    min_repeat: int,
    max_repeat: int,
) -> Tuple[int, int, float, int, int, int, int, int, bool, int, Optional[int], Optional[int]]:
    """Summarize one accession's GenBank annotations for the QC output table."""
    cds_total = 0
    cds_phrogs = 0
    major_head_hits = 0
    tail_hits = 0
    terminase_hits = 0

    seq_first = None
    genome_len = 0
    records_n = 0

    _ic("parse_genbank", str(gb_path))

    for rec in SeqIO.parse(str(gb_path), "genbank"):
        records_n += 1
        if seq_first is None:
            seq_first = str(rec.seq).upper()
        genome_len += len(rec.seq)

        for feat in rec.features:
            if feat.type != "CDS":
                continue
            cds_total += 1
            txt = _qualifier_text(feat)

            if txt:
                if PHROG_RE.search(txt):
                    cds_phrogs += 1
                if MAJOR_HEAD_RE.search(txt):
                    major_head_hits += 1
                if TAIL_RE.search(txt):
                    tail_hits += 1
                if TERMINASE_RE.search(txt):
                    terminase_hits += 1

    _ic(
        "parsed_records",
        records_n,
        "genome_len",
        genome_len,
        "cds_total",
        cds_total,
        "cds_phrogs",
        cds_phrogs,
        "major_head_hits",
        major_head_hits,
        "tail_hits",
        tail_hits,
        "terminase_hits",
        terminase_hits,
    )

    if seq_first is None:
        # nothing parsed
        return 0, 0, 0.0, 0, 0, 0, 0, 0, True, 0, None, None

    non_gatc = count_non_gatc(seq_first)
    phrogs_pct = (cds_phrogs / cds_total * 100.0) if cds_total else 0.0
    missing_any = (major_head_hits == 0) or (tail_hits == 0) or (terminase_hits == 0)

    end_rep_len, end_rep_start, end_rep_end = find_end_repeat_prefix_in_tail(
        seq_first,
        tail_window=tail_window,
        min_repeat=min_repeat,
        max_repeat=max_repeat,
    )

    return (
        cds_total,
        cds_phrogs,
        phrogs_pct,
        non_gatc,
        genome_len,
        major_head_hits,
        tail_hits,
        terminase_hits,
        missing_any,
        end_rep_len,
        end_rep_start,
        end_rep_end,
    )


def main() -> int:
    args = parse_args()

    _ic.enabled = bool(args.verbose)
    if _ic.enabled:
        if ic is None:
            print("[WARNING] --verbose set but icecream is not installed. Install with: pip install icecream", file=sys.stderr)
        else:
            ic.configureOutput(prefix="[ic] ")
            ic("verbose_enabled")

    in_path = Path(args.infile)
    db_root = Path(args.db_root).expanduser()

    if not in_path.exists():
        print(f"[ERROR] Input not found: {in_path}", file=sys.stderr)
        return 2
    if not db_root.exists():
        print(f"[ERROR] DB root not found: {db_root}", file=sys.stderr)
        return 2

    rows, fieldnames = open_gz_tsv(in_path)
    _ic("input_header", fieldnames[:60], "ncols", len(fieldnames), "nrows", len(rows))

    if len(rows) == 0:
        print("[ERROR] Input TSV has header but zero data rows.", file=sys.stderr)
        return 2
    if "Accession" not in fieldnames:
        print(f"[ERROR] Column 'Accession' not found. Columns: {fieldnames}", file=sys.stderr)
        return 2

    out_fh = sys.stdout if args.out == "-" else open(args.out, "w", newline="")
    missing_any_genbank = False
    processed = 0

    try:
        w = csv.writer(out_fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "Accession",
                "gb_path",
                "cds_total",
                "cds_phrogs",
                "phrogs_pct",
                "non_gatc_bases",
                "genome_length_bp",
                "major_head_hits",
                "tail_hits",
                "terminase_hits",
                "missing_any_hallmark",
                "end_repeat_len",
                "end_repeat_start",
                "end_repeat_end",
                "status",
            ]
        )

        for row in rows:
            acc = (row.get("Accession") or "").strip()
            if not acc:
                continue
            processed += 1

            gb = find_genbank_file(db_root, acc)
            if gb is None:
                missing_any_genbank = True
                # treat as problematic in missing-only mode too
                if (not args.report_missing_hallmarks_only) or True:
                    w.writerow([acc, "", 0, 0, "0.00", 0, 0, 0, 0, 0, 1, 0, "", "", "missing_genbank_or_dir"])
                continue

            try:
                (
                    cds_total,
                    cds_phrogs,
                    phrogs_pct,
                    non_gatc,
                    glen,
                    mh,
                    tail,
                    ter,
                    missing_any_hallmark,
                    end_rep_len,
                    end_rep_start,
                    end_rep_end,
                ) = summarise_genbank(
                    gb,
                    tail_window=args.tail_window,
                    min_repeat=args.min_repeat,
                    max_repeat=args.max_repeat,
                )

                if args.report_missing_hallmarks_only and not missing_any_hallmark:
                    continue

                w.writerow(
                    [
                        acc,
                        str(gb),
                        cds_total,
                        cds_phrogs,
                        f"{phrogs_pct:.2f}",
                        non_gatc,
                        glen,
                        mh,
                        tail,
                        ter,
                        1 if missing_any_hallmark else 0,
                        end_rep_len,
                        end_rep_start if end_rep_start is not None else "",
                        end_rep_end if end_rep_end is not None else "",
                        "ok",
                    ]
                )
            except Exception as e:
                _ic("parse_error", acc, str(gb), repr(e))
                w.writerow([acc, str(gb), 0, 0, "0.00", 0, 0, 0, 0, 0, 1, 0, "", "", f"parse_error:{type(e).__name__}"])

        _ic("processed_accessions", processed)
        if processed == 0:
            print("[ERROR] No non-empty values found under the 'Accession' column.", file=sys.stderr)
            return 2

    finally:
        if out_fh is not sys.stdout:
            out_fh.close()

    if args.strict and missing_any_genbank:
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
