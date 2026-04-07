#!/usr/bin/env python3
"""
genus_size_outliers_qc.py

Standalone monthly QC script:
- Reads an input TSV/TSV.GZ
- Finds the genus column and genome-size column (or accepts explicit names)
- For each genus with >= min_n genomes, computes median, Q1, Q3, IQR
- Flags genome-size outliers using Tukey fences: < Q1 - k*IQR or > Q3 + k*IQR
- Writes an outliers table (TSV) + optional genus summary table (TSV)

Example:
  python genus_size_outliers_qc.py \
    -i 4Jan2026_data_excluding_refseq.tsv.gz \
    -o qc_outliers.tsv \
    --summary qc_genus_summary.tsv \
    --verbose
"""

from __future__ import annotations

import argparse
import gzip
import io
import sys
from pathlib import Path
from typing import Optional, Tuple, List, Dict

import pandas as pd


DEFAULT_GENUS_CANDIDATES = [
    "Genus", "genus",
    "Virus GENUS", "Virus genus",
    "virus_genus", "tax_genus",
    "Genus_name", "genus_name",
]

DEFAULT_SIZE_CANDIDATES = [
    "Genome_Length_bp", "Genome length", "Genome Length", "GenomeLength",
    "genome_length", "genome_length_bp",
    "Length", "length",
    "Genome size", "Genome Size", "GenomeSize",
    "seq_len", "Sequence length", "Sequence Length",
]


def read_table(path: Path, sep: str = "\t", dtype: Optional[Dict[str, str]] = None) -> pd.DataFrame:
    """Read a TSV or gzipped TSV into a dataframe."""
    if str(path).endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return pd.read_csv(fh, sep=sep, low_memory=False, dtype=dtype)
    return pd.read_csv(path, sep=sep, low_memory=False, dtype=dtype)


def pick_column(df: pd.DataFrame, explicit: Optional[str], candidates: List[str], label: str) -> str:
    """Resolve a column name from an explicit override or a ranked candidate list."""
    if explicit:
        if explicit not in df.columns:
            raise SystemExit(f"[ERROR] {label} column '{explicit}' not found. Available columns: {list(df.columns)[:30]} ...")
        return explicit

    # case-insensitive exact match
    lower_map = {c.lower(): c for c in df.columns}
    for cand in candidates:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]

    raise SystemExit(
        f"[ERROR] Could not auto-detect {label} column.\n"
        f"  Tried: {candidates}\n"
        f"  Available columns (first 40): {list(df.columns)[:40]}\n"
        f"  Please pass --{label.lower().replace(' ', '-')}-col <COLUMN_NAME>."
    )


def safe_numeric(series: pd.Series) -> pd.Series:
    """Convert a series to numeric values while coercing bad cells to NaN."""
    return pd.to_numeric(series, errors="coerce")


def compute_outliers(
    df: pd.DataFrame,
    genus_col: str,
    size_col: str,
    acc_col: Optional[str],
    min_n: int,
    k: float,
    drop_unclassified: bool,
    unclassified_values: List[str],
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Compute per-genus genome-size outliers using the script's thresholding rules."""
    work = df.copy()

    # Clean genus values
    work[genus_col] = work[genus_col].astype(str).str.strip()
    if drop_unclassified:
        bad = set(v.strip().lower() for v in unclassified_values)
        work = work[~work[genus_col].str.lower().isin(bad)]

    # Genome size numeric
    work[size_col] = safe_numeric(work[size_col])
    work = work.dropna(subset=[genus_col, size_col])

    # Optional accession/id
    if acc_col is None:
        acc_col = None
    else:
        if acc_col not in work.columns:
            raise SystemExit(f"[ERROR] Accession/ID column '{acc_col}' not found.")

    # Group stats
    g = work.groupby(genus_col, dropna=False)

    # Filter genera with enough genomes
    counts = g[size_col].size().rename("n_in_genus")
    eligible = counts[counts >= min_n].index
    work = work[work[genus_col].isin(eligible)].copy()
    g2 = work.groupby(genus_col, dropna=False)

    # Quantiles and fences per genus
    q1 = g2[size_col].quantile(0.25).rename("q1")
    q3 = g2[size_col].quantile(0.75).rename("q3")
    median = g2[size_col].median().rename("median")
    iqr = (q3 - q1).rename("iqr")
    lower = (q1 - k * iqr).rename("lower_fence")
    upper = (q3 + k * iqr).rename("upper_fence")

    summary = pd.concat([counts.loc[eligible].rename("n_in_genus"), q1, q3, iqr, median, lower, upper], axis=1).reset_index()
    summary = summary.rename(columns={genus_col: "Genus"}).sort_values(["n_in_genus", "Genus"], ascending=[False, True])

    # Join back for per-row outlier calling
    stats = summary.set_index("Genus")[["n_in_genus", "q1", "q3", "iqr", "median", "lower_fence", "upper_fence"]]
    work = work.join(stats, on=genus_col)

    # Determine outliers
    work["outlier_type"] = ""
    #work.loc[work[size_col] < work["lower_fence"], "outlier_type"] = "SMALL"
    #work.loc[work[size_col] > work["upper_fence"], "outlier_type"] = "LARGE"
    #outliers = work[work["outlier_type"] != ""].copy()
    work["outlier_type"] = ""
    work.loc[work[size_col] <= 0.8 * work["median"], "outlier_type"] = "SMALL"
    work.loc[work[size_col] >= 1.2 * work["median"], "outlier_type"] = "LARGE"
    outliers = work[work["outlier_type"] != ""].copy()
    # Fold vs median (helpful QC metric)
    outliers["fold_vs_median"] = outliers[size_col] / outliers["median"]

    # Build outliers table
    keep_cols = []
    if acc_col:
        keep_cols.append(acc_col)
    keep_cols += [genus_col, size_col, "outlier_type", "fold_vs_median",
                  "n_in_genus", "median", "q1", "q3", "iqr", "lower_fence", "upper_fence"]

    outliers_df = outliers[keep_cols].copy()
    outliers_df = outliers_df.rename(columns={
        genus_col: "Genus",
        size_col: "Genome_Length_bp",
        acc_col if acc_col else "": "Accession"  # harmless if acc_col None
    })

    # If no accession col, ensure first columns still make sense
    if not acc_col:
        outliers_df = outliers_df.rename(columns={"": "Accession"})

    # Sort for review
    outliers_df = outliers_df.sort_values(
        ["Genus", "outlier_type", "fold_vs_median", "Genome_Length_bp"],
        ascending=[True, True, True, True],
    )

    return outliers_df, summary


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    """Write a dataframe as TSV with missing values left blank."""
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for the genus-size QC workflow."""
    p = argparse.ArgumentParser(
        description="Monthly QC: detect genome-size outliers within each genus using IQR fences."
    )
    p.add_argument("-i", "--input", required=True, help="Input TSV or TSV.GZ file")
    p.add_argument("-o", "--outliers", required=True, help="Output TSV for outlier genomes")

    p.add_argument("--summary", default=None, help="Optional output TSV for per-genus stats")
    p.add_argument("--sep", default="\t", help="Input delimiter (default: tab)")

    p.add_argument("--genus-col", default=None, help="Column name for genus (auto-detect by default)")
    p.add_argument("--size-col", default=None, help="Column name for genome size in bp (auto-detect by default)")
    p.add_argument("--acc-col", default=None, help="Optional column name for accession/ID (e.g. Accession)")

    p.add_argument("--min-n", type=int, default=5, help="Minimum genomes per genus to compute IQR/median (default: 5)")
    p.add_argument("--k", type=float, default=1.5, help="IQR multiplier for fences (default: 1.5)")

    p.add_argument(
        "--drop-unclassified",
        action="store_true",
        help="Drop rows where genus is unclassified/unspecified/na (recommended)",
    )
    p.add_argument(
        "--unclassified-values",
        default="Unclassified,unclassified,Unspecified,unspecified,NA,N/A,nan,None,none,",
        help="Comma-separated genus values to treat as unclassified (used with --drop-unclassified)",
    )

    p.add_argument("--verbose", action="store_true", help="Print progress to stderr")
    return p.parse_args()


def main() -> int:
    """Run the genus-size outlier QC and write the requested reports."""
    args = parse_args()
    in_path = Path(args.input)
    out_path = Path(args.outliers)
    sum_path = Path(args.summary) if args.summary else None

    if args.verbose:
        print(f"[INFO] Reading: {in_path}", file=sys.stderr)

    df = read_table(in_path, sep=args.sep)

    genus_col = pick_column(df, args.genus_col, DEFAULT_GENUS_CANDIDATES, "Genus")
    size_col = pick_column(df, args.size_col, DEFAULT_SIZE_CANDIDATES, "Genome size")
    acc_col = args.acc_col
    if acc_col is None:
        # attempt auto-detect accession-like columns (optional)
        for cand in ["Accession", "accession", "Genome", "genome", "Virus", "virus", "Accession_ID", "Accession ID"]:
            if cand in df.columns:
                acc_col = cand
                break

    if args.verbose:
        print(f"[INFO] Using genus column: {genus_col}", file=sys.stderr)
        print(f"[INFO] Using size column : {size_col}", file=sys.stderr)
        if acc_col:
            print(f"[INFO] Using accession column: {acc_col}", file=sys.stderr)
        else:
            print(f"[INFO] No accession column set (pass --acc-col if you want one)", file=sys.stderr)

    unclassified_values = [x.strip() for x in args.unclassified_values.split(",") if x.strip() != ""]

    outliers_df, summary_df = compute_outliers(
        df=df,
        genus_col=genus_col,
        size_col=size_col,
        acc_col=acc_col,
        min_n=args.min_n,
        k=args.k,
        drop_unclassified=args.drop_unclassified,
        unclassified_values=unclassified_values,
    )

    # Write outputs
    if args.verbose:
        print(f"[INFO] Writing outliers TSV: {out_path} (n={len(outliers_df):,})", file=sys.stderr)
    write_tsv(outliers_df, out_path)

    if sum_path:
        if args.verbose:
            print(f"[INFO] Writing genus summary TSV: {sum_path} (genera={len(summary_df):,})", file=sys.stderr)
        write_tsv(summary_df, sum_path)

    # Console summary
    total_outliers = len(outliers_df)
    small = (outliers_df["outlier_type"] == "SMALL").sum() if "outlier_type" in outliers_df.columns else 0
    large = (outliers_df["outlier_type"] == "LARGE").sum() if "outlier_type" in outliers_df.columns else 0

    print(
        f"[DONE] Outliers: {total_outliers:,} (SMALL={small:,}, LARGE={large:,}) | "
        f"Genus groups analysed (>= {args.min_n}): {summary_df.shape[0]:,}",
        file=sys.stderr,
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
