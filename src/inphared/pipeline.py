#!/usr/bin/env python3
"""
INPHARED (Python rewrite) - patched

Patch included:
- Canonicalise accessions by removing version suffix: PQ621116.1 -> PQ621116
- Use canonical accession for:
  - per-genome FASTA filename: GenomesDB/<ACC>.fasta
  - Prokka outdir: GenomesDB/<ACC>/
  - Prokka --prefix <ACC>
  - Prokka --locustag <ACC>
  - Prokka input FASTA (positional): GenomesDB/<ACC>.fasta

Other notes:
- Writes two combined FASTAs: all genomes + excluding RefSeq (NC_)
- Keeps GenBank/FASTA record headers unchanged (only filenames/Prokka IDs use canonical accession)
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import gzip
import hashlib
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
import os
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import pandas as pd
from Bio import SeqIO
from Bio.Seq import UndefinedSequenceError
from Bio.SeqRecord import SeqRecord


# ----------------------------
# Optional extras (tqdm, icecream)
# ----------------------------

try:
    from tqdm import tqdm  # type: ignore
except Exception:  # pragma: no cover
    def tqdm(x, **kwargs):  # type: ignore
        return x


def setup_debug(verbose: bool):
    """icecream is optional; only emits output in verbose mode."""
    if not verbose:
        return None
    try:
        from icecream import ic  # type: ignore
        ic.configureOutput(prefix="ic| ")
        return ic
    except Exception:
        return None


# ----------------------------
# Utilities
# ----------------------------


def eprint(*args, **kwargs):
    """Print to stderr so progress and warnings stay separate from data outputs."""
    print(*args, file=sys.stderr, **kwargs)


def run_cmd(cmd: List[str], *, check: bool = True, capture: bool = False) -> subprocess.CompletedProcess:
    """Run a command safely (no shell)."""
    if capture:
        return subprocess.run(cmd, check=check, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return subprocess.run(cmd, check=check)


def which(tool: str) -> Optional[str]:
    """Resolve an executable from PATH."""
    return shutil.which(tool)


def ensure_dir(path: Path) -> None:
    """Create a directory tree if it does not already exist."""
    path.mkdir(parents=True, exist_ok=True)


def resolve_input_path(path: Optional[Path]) -> Optional[Path]:
    """Resolve a user path, then fall back to a path relative to this module."""
    if path is None:
        return None
    expanded = path.expanduser()
    if expanded.exists() or expanded.is_absolute():
        return expanded
    alt = Path(__file__).resolve().parent / expanded
    return alt if alt.exists() else expanded


def today_stamp() -> str:
    # Perl: strftime"%e%b%Y", gmtime; then remove spaces => e.g. 3Jan2026
    dt = datetime.now(timezone.utc)
    return f"{dt.day}{dt.strftime('%b%Y')}"


def read_list_file(path: Optional[Path]) -> List[str]:
    """Read the first token from each non-empty, non-comment line in a text file."""
    if not path:
        return []
    items: List[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            items.append(line.split()[0])
    return items


def read_accessions_from_data_tsv(path: Optional[Path]) -> set[str]:
    """Load canonical accessions from an exported INPHARED data table."""
    if not path:
        return set()
    df = pd.read_csv(path, sep="\t", usecols=["Accession"], dtype={"Accession": str}, low_memory=False)
    return {canonical_accession(str(x)) for x in df["Accession"].dropna().astype(str)}


def read_previous_data_frame(path: Optional[Path]) -> pd.DataFrame:
    """Load a previous exported data table and canonicalize its Accession column."""
    if not path:
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t", dtype={"Accession": str}, low_memory=False)
    if "Accession" not in df.columns:
        raise ValueError("Previous data TSV must contain an Accession column")
    df["Accession"] = df["Accession"].astype(str).map(canonical_accession)
    return df


def warn_missing_inclusion_accessions(include_path: Optional[Path], previous_data_tsv: Optional[Path]) -> List[str]:
    """Warn when inclusion-list accessions are absent from the previous data table."""
    include_path = resolve_input_path(include_path)
    previous_data_tsv = resolve_input_path(previous_data_tsv)
    if not include_path or not previous_data_tsv:
        return []

    include_accs = [canonical_accession(x) for x in read_list_file(include_path)]
    if not include_accs:
        return []

    previous_accessions = read_accessions_from_data_tsv(previous_data_tsv)
    missing = [acc for acc in include_accs if acc not in previous_accessions]
    if missing:
        eprint(
            "[WARNING] Inclusion accessions missing from previous dataset "
            f"({len(missing)}): {', '.join(missing)}"
        )
    return missing


def read_accessions_from_genbank(path: Path) -> set[str]:
    """Collect canonical accessions from a GenBank file."""
    accessions: set[str] = set()
    for rec in SeqIO.parse(str(path), "genbank"):
        acc_raw = rec.annotations.get("accessions", [rec.id])[0]
        accessions.add(canonical_accession(str(acc_raw)))
    return accessions


def build_genomesdb_index(genomesdb: Path) -> Dict[str, Dict[str, Path]]:
    """Index reusable GenomesDB assets once for fast downstream lookups."""
    index: Dict[str, Dict[str, Path]] = {}
    if not genomesdb.exists():
        return index

    with os.scandir(genomesdb) as entries:
        for entry in entries:
            name = entry.name
            if entry.is_file():
                if name.endswith(".fasta"):
                    acc = canonical_accession(name[:-6])
                    index.setdefault(acc, {})["fasta"] = Path(entry.path)
            elif entry.is_dir():
                acc = canonical_accession(name)
                acc_dir = Path(entry.path)
                index.setdefault(acc, {})["dir"] = acc_dir
                faa = acc_dir / f"{acc}.faa"
                gbk = acc_dir / f"{acc}.gbk"
                gbf = acc_dir / f"{acc}.gbf"
                if faa.exists():
                    index[acc]["faa"] = faa
                if gbk.exists():
                    index[acc]["gbk"] = gbk
                if gbf.exists():
                    index[acc]["gbf"] = gbf

    return index


def accepted_accessions_from_records(records: List[SeqRecord]) -> List[str]:
    """Extract canonical accessions from accepted GenBank records."""
    return [canonical_accession(str(r.annotations.get("accessions", [r.id])[0])) for r in records]


def build_manifest_rows(records: List[SeqRecord], genomesdb: Path) -> List[Dict[str, object]]:
    """Build the stage-1 manifest rows used as the handoff to later stages."""
    rows: List[Dict[str, object]] = []
    for rec in records:
        acc_raw = rec.annotations.get("accessions", [rec.id])[0]
        acc = canonical_accession(str(acc_raw))
        desc = rec.annotations.get("organism", rec.description or "")
        try:
            length = len(rec.seq)
            seq_str = str(rec.seq)
        except UndefinedSequenceError:
            continue

        pergc = gc_percent(seq_str)
        jumbo = jumbo_flag(length)
        molecule = get_molecule(rec)
        mod_date = get_modification_date(rec)
        division = get_division(rec)
        isolation_host = extract_isolation_host(rec)
        host = infer_host_from_species_and_tax(rec)
        lowest, genus, subfamily, family, order, cls, phylum, kingdom, realm, baltimore, class_scalar = parse_taxonomy(rec)

        rows.append({
            "Accession": acc,
            "Description": desc,
            "Classification": class_scalar,
            "Genome Length (bp)": length,
            "Jumbophage": jumbo,
            "molGC (%)": pergc,
            "Molecule": molecule,
            "Modification Date": mod_date,
            "Host": host,
            "Lowest Taxa": lowest,
            "Genus": genus,
            "Sub-family": subfamily,
            "Family": family,
            "Order": order,
            "Class": cls,
            "Phylum": phylum,
            "Kingdom": kingdom,
            "Realm": realm,
            "Baltimore Group": baltimore,
            "Genbank Division": division,
            "Isolation Host (beware inconsistent and nonsense values)": isolation_host,
            "Is RefSeq": is_refseq(acc),
            "Per FASTA Path": str(genomesdb / f"{acc}.fasta"),
            "Prokka Dir": str(genomesdb / acc),
            "Prokka FAA Path": str(genomesdb / acc / f"{acc}.faa"),
            "Prokka GBK Path": str(genomesdb / acc / f"{acc}.gbk"),
            "Prokka GBF Path": str(genomesdb / acc / f"{acc}.gbf"),
        })

    return rows


def read_accepted_manifest(path: Optional[Path]) -> pd.DataFrame:
    """Load the accepted-manifest TSV and canonicalize its Accession column."""
    if not path:
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t", dtype={"Accession": str}, low_memory=False)
    if "Accession" not in df.columns:
        raise ValueError("Accepted manifest TSV must contain an Accession column")
    df["Accession"] = df["Accession"].astype(str).map(canonical_accession)
    return df


def deterministic_hex(label: str) -> str:
    """Deterministic colour from a string label."""
    h = hashlib.md5(label.encode("utf-8")).hexdigest()
    return f"#{h[:6].upper()}"


def is_refseq(accession: str) -> bool:
    """Identify RefSeq accessions by their NC_ prefix."""
    return accession.startswith("NC_")


def canonical_accession(acc: str) -> str:
    """
    Drop version suffix: PQ621116.1 -> PQ621116
    If no dot exists, returns unchanged.
    """
    return acc.split(".", 1)[0]


def safe_symlink(src: Path, dest: Path) -> None:
    """Create/update a symlink dest -> src."""
    src = src.expanduser().resolve()
    if dest.exists() or dest.is_symlink():
        try:
            if dest.is_symlink() and dest.resolve() == src.resolve():
                return
        except Exception:
            pass
        dest.unlink()
    dest.symlink_to(src)


# ----------------------------
# Filtering logic (ported from Perl)
# ----------------------------

MANUAL_INCLUDE_ACCESSIONS = set("""
NC_002180 NC_008355 NC_019920 NC_019922 NC_027984 NC_028993 NC_028994 NC_028651 NC_025471 NC_026013 NC_025444 NC_029032 NC_028998
NC_004173 NC_004174 NC_004175 NC_004171 NC_004170 NC_003301 NC_003300 NC_003299 NC_003714 NC_003715 NC_003716 NC_023586 NC_021866
NC_020869 NC_026612 NC_026613 NC_024711 NC_026582 JN377905
""".split())

CODE15_ACCESSIONS = set("""
MK250015 MK250016 MK250017 MK250018 MK250019 MK250020 MK250021 MK250022 MK250023 MK250024 MK250025 MK250026 MK250027 MK250028 MK250029
""".split())

NONSENSE_HOSTS = re.compile(
    r"^(Huginn|Muninn|OM|Peromfec|Pinkberry|Satellite|Methylophilaceae|Idiomarinaceae|Chlorobiaceae|Alteromonadaceae|abalone|ANMV-1|Archaeal|Deep|Halocynthia|His|His2|IAS|Los|Marine|Salicola|Stx|Hardygib1|CrAss-like|Proteobacteria|Aquificae|Erysiphe|Methylophilales|Sulfolobales|TM|uncultured)$",
    re.IGNORECASE,
)


###ADD in host fixes
HOST_FIXES = [
    ("Enterobacterial", "Enterobacteria"),
    ("Enterococus", "Enterococcus"),
    ("Entercoccus", "Enterococcus"),
    ("Eschericha", "Escherichia"),
    ("Panteoa", "Pantoea"),
    ("Pseudomonad", "Pseudomonas"),
    ("Baciilus", "Bacillus"),
    ("Kelbsiella", "Klebsiella"),
    ("Pectinobacterium", "Pectobacterium"),
    ("Stretomyces", "Streptomyces"),
    ("Synechoccus", "Synechococcus"),
    ("Escehrichia", "Escherichia"),
    ("Escherchia", "Escherichia"),
    ("Klebseilla", "Klebsiella"),
    ("Klebslella", "Klebsiella"),
    ("Psuedomonas", "Pseudomonas"),
    ("Erythrobactor", "Erythrobacter"),
    ("Enteroccous", "Enterococcus"),
    ("Protaetiibacter", "Protaetiibacterium"),
]


#correct hosts
ISOLATION_HOST_CANONICAL = {
    "mycobacterium smegmatis str. mc2 155": "Mycobacterium smegmatis str. MC2 155",
    "synechococcus sp. wh7803": "Synechococcus sp. WH7803",
    "escherichia coli k-12 subsr. mg1655": "Escherichia coli K-12 subsr. MG1655",
    "propionibacterium acnes atcc 6919": "Propionibacterium acnes ATCC 6919",
    "microbacterium foliorum nrrl b-24224 sea": "Microbacterium foliorum NRRL B-24224 SEA",
}


def passes_filter(record: SeqRecord, exclusion: set[str]) -> bool:
    """Apply the current INPHARED acceptance rules to one GenBank record."""
    acc_raw = record.annotations.get("accessions", [record.id])[0]
    acc = canonical_accession(str(acc_raw))
    desc = record.description or ""
    length = len(record.seq)

    if acc in exclusion:
        return False

    if acc in MANUAL_INCLUDE_ACCESSIONS:
        return True

    cond1 = bool(re.search(r"complete", desc, re.I) and re.search(r"genome", desc, re.I) and length > 100)
    cond2 = bool(length > 10000)
    cond3 = bool(length > 10000 and re.search(r"complete", desc, re.I) and re.search(r"sequence", desc, re.I))

    return cond1 or cond2 or cond3


def jumbo_flag(length_bp: int) -> str:
    """Encode the current jumbophage threshold as the historical TRUE/FALSE string."""
    return "TRUE" if length_bp >= 200000 else "FALSE"


def gc_percent(seq: str) -> float:
    """Calculate GC percentage for a raw sequence string."""
    if not seq:
        return 0.0
    gc = sum(1 for c in seq if c in "gGcC")
    return round((gc / len(seq)) * 100.0, 3)


def get_modification_date(record: SeqRecord) -> str:
    """Extract the most relevant modification date from a GenBank record."""
    d = record.annotations.get("date") or record.annotations.get("dates")
    if isinstance(d, list) and d:
        return str(d[0])
    if isinstance(d, str):
        return d
    return "NA"


def get_molecule(record: SeqRecord) -> str:
    """Extract molecule type text from a GenBank record."""
    return record.annotations.get("molecule_type", record.annotations.get("molecule", "NA"))


def get_division(record: SeqRecord) -> str:
    """Extract the GenBank division value from a record."""
    return record.annotations.get("data_file_division", record.annotations.get("division", "NA"))


def extract_isolation_host(record: SeqRecord) -> str:
    """Read and normalize the source-feature host qualifier when present."""
    isolation_host = "Unspecified"
    for feat in record.features:
        if feat.type != "source":
            continue
        quals = getattr(feat, "qualifiers", {}) or {}
        if "host" in quals and quals["host"]:
            isolation_host = str(quals["host"][0])
            break
        for k, v in quals.items():
            if k.lower().startswith("lab_host") and v:
                isolation_host = str(v[0])
                break
    return normalize_isolation_host(isolation_host)


def normalize_isolation_host(value: str) -> str:
    """Normalize common host spelling variants and historical naming quirks."""
    host = (value or "").strip()
    if not host:
        return "Unspecified"

    host = re.sub(r"\s+", " ", host)

    if re.fullmatch(r"mycobacterium\s+smeg[^\s]*\s+(?:str\.\s+)?mc(?:#|\(?2\)?\s*|\^?2\s*|)?155", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["mycobacterium smegmatis str. mc2 155"]
    if re.fullmatch(r"mycobacterium\s+smeg[^\s]*mc(?:#|\(?2\)?\s*|\^?2\s*|)?155", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["mycobacterium smegmatis str. mc2 155"]
    if re.fullmatch(r"mycolicibacterium\s+smegmatis.*", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["mycobacterium smegmatis str. mc2 155"]
    if re.fullmatch(r"synechococcus\s+sp\.\s+wh\s*7803", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["synechococcus sp. wh7803"]
    if re.fullmatch(r"escherichia\s+coli\s+k-?12(?:\s+subsr\.)?\s+mg1655", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["escherichia coli k-12 subsr. mg1655"]
    if re.fullmatch(r"propionibacterium\s+acnes#?\s*atcc\s*6919", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["propionibacterium acnes atcc 6919"]
    if re.fullmatch(r"microbacterium\s+foliorum\s+nrrl\s+b-24224[- ]sea", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["microbacterium foliorum nrrl b-24224 sea"]
    if re.fullmatch(r"cutibacterium\s+acne", host, flags=re.I):
        return "Cutibacterium acnes"
    if re.fullmatch(r"enterobacter\s+cloacae\s+clinial\s+isolate\s+ec7", host, flags=re.I):
        return "Enterobacter cloacae clinical isolate EC7"
    if re.fullmatch(r"microbacterium\s+foliorum\s+nrrl\s+b-24244\s+sea", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["microbacterium foliorum nrrl b-24224 sea"]
    if re.fullmatch(r"microbacterium\s+foliorum\s+nrrl\s+b-2424\s+sea", host, flags=re.I):
        return ISOLATION_HOST_CANONICAL["microbacterium foliorum nrrl b-24224 sea"]
    if re.fullmatch(r"arthrobacter\s+sp\.\s+atcc\s+20122", host, flags=re.I):
        return "Arthrobacter sp. ATCC 21022"
    if re.fullmatch(r"arthrobacter\s+atrocyaneous\s+nrrl\s+b-2883", host, flags=re.I):
        return "Arthrobacter atrocyaneus NRRL B-2883"

    return host


def infer_host_from_species_and_tax(record: SeqRecord) -> str:
    """Infer a coarse host label from organism text and taxonomy metadata."""
    species_string = record.annotations.get("organism", "") or ""
    scalar_classification = " ".join(record.annotations.get("taxonomy", []) or [])

    host = "Unspecified"
    s = species_string

    def cleanup(x: str) -> str:
        return re.sub(r"[ \t\n]+", "", x)

    if re.search(r" prophage", s, re.I):
        left = s.split("prophage", 1)[0]
        m = re.match(r"([A-Za-z]+)", left)
        host = cleanup(m.group(1) if m else left)

    if re.search(r" bacteriophage", s, re.I):
        left = s.split("phage", 1)[0]
        m = re.match(r"([A-Za-z]+)", left)
        host = cleanup(m.group(1) if m else left)

    if re.search(r" phage", s):
        left = s.split("phage", 1)[0]
        m = re.match(r"([A-Za-z]+)", left)
        host = cleanup(m.group(1) if m else left)

    if re.search(r" Phage", s):
        left = s.split("Phage", 1)[0]
        m = re.match(r"([A-Za-z]+)", left)
        host = cleanup(m.group(1) if m else left)

    if re.search(r" virus", s, re.I):
        left = s.split("virus", 1)[0]
        pos = left.find(" ")
        host = cleanup(left[: pos + 1] if pos >= 0 else left)

    # Manual host mappings
    if re.search(r"Cyanophage S-|Cyanophage KBS-|Cyanophage Syn", s):
        host = "Synechococcus"
    if re.search(r"Cyanophage P-|Cyanophage 9515-10a|Cyanophage MED4-117|Cyanophage NATL|Cyanophage PSS2|Cyanophage SS120-1", s):
        host = "Prochlorococcus"
    if re.search(r"Enterobacteriaphage", s):
        host = "Enterobacteria"
    if re.search(r"Mycobacteriophage", s):
        host = "Mycobacterium"
    if re.search(r"Sulfolobus", s):
        host = "Sulfolobus"
    if re.search(r"Vibriophage", s):
        host = "Vibrio"
    if re.search(r"Saline Natrinema", s):
        host = "Natrinema"
    if re.search(r"Stx1_JNE110649", s):
        host = "Escherichia"

    if re.search(r"Enterobacteria", s) and re.search(r"Escherichia", scalar_classification):
        host = "Escherichia"

    if host and NONSENSE_HOSTS.match(host):
        host = "Unspecified"

    for a, b in HOST_FIXES:
        host = re.sub(a, b, host, flags=re.I)

    return host or "Unspecified"


def parse_taxonomy(record: SeqRecord) -> Tuple[str, str, str, str, str, str, str, str, str, str, str]:
    """Extract the taxonomy fields used by the exported INPHARED tables."""
    taxonomy = record.annotations.get("taxonomy", []) or []
    classification_scalar = " ".join(taxonomy)

    genus = "Unclassified"
    subfamily = "Unclassified"
    family = "Unclassified"
    order = "Unclassified"
    cls = "Unclassified"
    phylum = "Unclassified"
    kingdom = "Unclassified"
    realm = "Unclassified"
    baltimore = "Unclassified"

    for preword in taxonomy:
        for word in str(preword).split():
            if re.match(r"^[A-Z][a-z]*virus$", word) and not re.match(r"^virus$", word, re.I):
                genus = word
            if re.match(r"^[A-Z][a-z]*virinae$", word):
                subfamily = word
            if re.match(r"^[A-Z][a-z]*viridae$", word):
                family = word
            if re.match(r"^[A-Z][a-z]*virales$", word):
                order = word
            if re.match(r"^[A-Z][a-z]*viricetes$", word):
                cls = word
            if re.match(r"^[A-Z][a-z]*viricota$", word):
                phylum = word
            if re.match(r"^[A-Z][a-z]*virae$", word):
                kingdom = word
            if re.match(r"^[A-Z][a-z]*viria$", word):
                realm = word

    lowest = "Unclassified"
    if genus != "Unclassified":
        lowest = genus
    elif subfamily != "Unclassified":
        lowest = subfamily
    elif family != "Unclassified":
        lowest = family

    if phylum in {"Dividoviricota", "Preplasmiviricota", "Taleaviricota", "Uroviricota"}:
        baltimore = "Group I"
    if phylum in {"Hofneiviricota", "Phixviricota", "Saleviricota"}:
        baltimore = "Group II"
    if phylum == "Duplornaviricota":
        baltimore = "Group III"
    if phylum == "Lenarviricota":
        baltimore = "Group IV"

    return lowest, genus, subfamily, family, order, cls, phylum, kingdom, realm, baltimore, classification_scalar


# ----------------------------
# Prokka parsing
# ----------------------------

def parse_prokka_metrics(genomesdb: Path, acc: str, genome_len: int) -> Tuple[int, float, float, float, str, int]:
    """
    acc is canonical accession (no version)
    Return:
      total_CDS, per_plus, per_minus, coding_capacity_pct, coding_warning, trna_count
    """
    prokka_dir = genomesdb / acc
    gbf = prokka_dir / f"{acc}.gbf"
    gbk = prokka_dir / f"{acc}.gbk"
    gb_path = gbf if gbf.exists() else gbk if gbk.exists() else None

    if gb_path is None:
        return 0, 0.0, 0.0, 0.0, "NA", 0

    try:
        rec = next(SeqIO.parse(str(gb_path), "genbank"))
    except Exception:
        return 0, 0.0, 0.0, 0.0, "NA", 0

    plus = 0
    minus = 0
    trna = 0
    coding_count = 0
    seen = set()

    for feat in rec.features:
        if feat.type == "CDS":
            strand = int(getattr(feat.location, "strand", 0) or 0)
            if strand > 0:
                plus += 1
            elif strand < 0:
                minus += 1

        if feat.type == "tRNA":
            trna += 1

        if feat.type == "source":
            continue

        try:
            start = int(feat.location.start)
            end = int(feat.location.end)
            flen = int(len(feat.location))
        except Exception:
            start = -1
            end = -1
            flen = 0

        barcode = (start, end, flen)
        if barcode in seen:
            continue
        seen.add(barcode)
        coding_count += flen

    total_cds = plus + minus
    per_plus = (plus / total_cds * 100.0) if total_cds else 0.0
    per_minus = (minus / total_cds * 100.0) if total_cds else 0.0

    coding_capacity = (coding_count / genome_len * 100.0) if genome_len else 0.0
    warning = "WARNING" if coding_capacity < 50.0 else "NA"

    return total_cds, per_plus, per_minus, coding_capacity, warning, trna


# ----------------------------
# Prokka execution (patched)
# ----------------------------

def run_prokka_one(
    prokka: str,
    genomesdb: Path,
    acc_raw: str,
    cpus: int,
    no_annotation: bool,
    force: bool
) -> Tuple[str, int, str]:
    """
    Run Prokka for one genome.
    Uses canonical accession (no version suffix) everywhere.
    """
    acc = canonical_accession(str(acc_raw))
    prokka_dir = genomesdb / acc

    # Only treat the run as complete if a primary GenBank output exists.
    gff = prokka_dir / f"{acc}.gff"
    gbk = prokka_dir / f"{acc}.gbk"
    gbf = prokka_dir / f"{acc}.gbf"
    if (not force) and (gbk.exists() or gbf.exists()):
        return acc, 0, "SKIP_EXISTS"

    # Input FASTA must exist
    contigs_fa = genomesdb / f"{acc}.fasta"
    if not contigs_fa.exists():
        return acc, 2, f"FAILED: missing input FASTA: {contigs_fa}"

    # If forcing, remove existing Prokka directory entirely
    if force and prokka_dir.exists():
        shutil.rmtree(prokka_dir)

    # ⚠️DO NOT create prokka_dir here — Prokka must do it itself

    cmd = [
        prokka,
        "--outdir", str(prokka_dir),
        "--prefix", acc,
        "--locustag", acc,
        "--cpus", str(cpus),
        "--quiet",
        str(contigs_fa),
    ]

    if no_annotation:
        cmd.insert(-1, "--noanno")

    if acc in CODE15_ACCESSIONS:
        cmd.insert(-1, "15")
        cmd.insert(-1, "--gcode")

    p = run_cmd(cmd, check=False, capture=True)
    if p.returncode != 0:
        msg = (p.stderr or "").strip()[:5000]
        return acc, p.returncode, f"FAILED: {msg}"

    return acc, 0, "OK"




# ----------------------------
# Download via EDirect
# ----------------------------

def chunked(iterable: List[str], n: int) -> Iterable[List[str]]:
    """Yield fixed-size batches from a list."""
    for i in range(0, len(iterable), n):
        yield iterable[i:i + n]


EDIRECT_ACCESSION_RE = re.compile(r"^[A-Za-z0-9_.]+$")


def download_genbank_edirect(
    include_accs: List[str],
    out_gb: Path,
    *,
    esearch: str,
    efilter: str,
    efetch: str,
    add_phg_div: bool = True,
    min_len: int = 1417,
    max_len: int = 800000,
) -> None:
    """
    Download GenBank records using EDirect subprocess piping.
    Uses chunked accession OR-queries to reduce query length issues.
    """
    tmp = out_gb.with_suffix(".tmp.gb")
    if tmp.exists():
        tmp.unlink()

    def validate_accessions(accessions: List[str]) -> List[str]:
        invalid = [acc for acc in accessions if not EDIRECT_ACCESSION_RE.fullmatch(acc)]
        if invalid:
            raise ValueError(
                "Invalid accession values for EDirect query: "
                + ", ".join(invalid[:10])
            )
        return accessions

    def is_empty_result(stderr1: str, stderr2: str, stderr3: str) -> bool:
        combined = " ".join((stderr1, stderr2, stderr3))
        return (
            "Empty result - nothing to do" in combined
            and "WebEnv value not found in efetch input" in combined
        )

    def fetch_query(query: str, append: bool) -> None:
        slen = f"{min_len}:{max_len} [SLEN]"
        mode = "ab" if append else "wb"
        with open(tmp, mode) as fh:
            p1 = subprocess.Popen(
                [esearch, "-db", "nucleotide", "-query", query],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            assert p1.stdout is not None
            p2 = subprocess.Popen(
                [efilter, "-query", slen],
                stdin=p1.stdout,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            p1.stdout.close()
            assert p2.stdout is not None
            p3 = subprocess.Popen(
                [efetch, "-format", "gb"],
                stdin=p2.stdout,
                stdout=fh,
                stderr=subprocess.PIPE,
                text=True,
            )
            p2.stdout.close()

            _, stderr1 = p1.communicate()
            _, stderr2 = p2.communicate()
            p3_rc = p3.wait()
            stderr3 = p3.stderr.read() if p3.stderr is not None else ""

            if is_empty_result(stderr1, stderr2, stderr3):
                return

            if p1.returncode != 0 or p2.returncode != 0 or p3_rc != 0:
                raise RuntimeError(
                    "EDirect pipeline failed: "
                    f"esearch={stderr1.strip()} "
                    f"efilter={stderr2.strip()} "
                    f"efetch={stderr3.strip()}"
                )

    first = True
    if include_accs:
        for block in chunked(validate_accessions(include_accs), 200):
            query = " OR ".join([f"{a}[Accession]" for a in block])
            fetch_query(query, append=not first)
            first = False

    if add_phg_div:
        fetch_query('"gbdiv_PHG"[prop]', append=not first)

    tmp.replace(out_gb)


# ----------------------------
# iTOL + vConTACT2 writers
# ----------------------------

def write_itol_colorstrip(path: Path, label: str, items: List[Tuple[str, str]]) -> None:
    """Write an iTOL colorstrip annotation file for categorical values."""
    categories = sorted({cat for _, cat in items})
    cat_colors = {cat: deterministic_hex(cat) if cat not in {"Unclassified", "Unspecified"} else "#D3D3D3"
                  for cat in categories}

    with path.open("w", encoding="utf-8") as out:
        out.write(f"# Colorstrip: {label}\n\n")
        out.write("DATASET_COLORSTRIP\n\n")
        out.write("SEPARATOR TAB\n\n")
        out.write(f"DATASET_LABEL\t{label}\n\n")
        out.write("COLOR\t#ff0000\n\n")
        out.write("COLOR_BRANCHES\t0\n\n")
        out.write(f"LEGEND_TITLE\t{label}\n\n")
        out.write("LEGEND_LABELS\t" + "\t".join(categories) + "\n\n")
        out.write("LEGEND_COLORS\t" + "\t".join(cat_colors[c] for c in categories) + "\n\n")
        out.write("LEGEND_SHAPES\t" + "\t".join(["2"] * len(categories)) + "\n\n")
        out.write("STRIP_WIDTH\t15\n\n")
        out.write("DATA\n\n")
        for node_id, cat in items:
            out.write(f"{node_id}\t{cat_colors[cat]}\t{cat}\n")


def write_itol_labels(path: Path, items: List[Tuple[str, str]]) -> None:
    """Write an iTOL node-label annotation file."""
    with path.open("w", encoding="utf-8") as out:
        out.write("# Node labels\n\nLABELS\n\nSEPARATOR TAB\n\nDATA\n\n")
        for node_id, desc in items:
            out.write(f"{node_id}\t{desc} ({node_id})\n")


def write_itol_simplebar(path: Path, label: str, items: List[Tuple[str, float]]) -> None:
    """Write an iTOL simple-bar annotation file for numeric values."""
    with path.open("w", encoding="utf-8") as out:
        out.write("# Simple bar\n\nDATASET_SIMPLEBAR\n\nSEPARATOR TAB\n\n")
        out.write(f"DATASET_LABEL\t{label}\n\n")
        out.write("COLOR\t#3186f5\n\nWIDTH\t100\n\nDATA\n\n")
        for node_id, value in items:
            out.write(f"{node_id}\t{value}\n")


def write_vcontact_annotation(path: Path, header: str, rows: List[Tuple[str, str, str, str]]) -> None:
    """Write one of the vConTACT2 sidecar annotation TSVs."""
    with path.open("w", encoding="utf-8") as out:
        out.write(header + "\n")
        for r in rows:
            out.write("\t".join(r) + "\n")


TAXMYPHAGE_TAXONOMY_FIELDS = [
    "Realm",
    "Kingdom",
    "Phylum",
    "Class",
    "Order",
    "Family",
    "Subfamily",
    "Genus",
    "Species",
    "Full_taxonomy",
    "Message",
]

DEFAULT_CHECKV_DATABASE = str(Path("~/Documents/checkv-db-v1.5").expanduser())
DEFAULT_PHABOX_DATABASE = str(Path("~/Documents/PhaBOX/phabox_db_v2_2").expanduser())
DEFAULT_PHAGELEADS_SCRIPT = str(Path("~/PhageLeads/phageleads_parallel.py").expanduser())
CHECKV_MERGE_EXCLUDE_COLUMNS = {"contig_id", "contig_length"}
LEGACY_STATUS_COLUMNS = ["checkVrun", "taxmyphage run", "phatyp run", "phageleads run"]


def normalize_taxmyphage_value(value: object) -> str:
    """Map empty or placeholder TaxMyPhage values to a consistent Unclassified label."""
    text = str(value or "").strip()
    if not text or text.lower() in {"nan", "none"}:
        return "Unclassified"
    if text == "Not Defined Yet":
        return "Unclassified"
    return text


def reorder_legacy_status_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Keep compatibility status columns grouped at the end of exported tables."""
    present = [col for col in LEGACY_STATUS_COLUMNS if col in df.columns]
    if not present:
        return df
    front = [col for col in df.columns if col not in present]
    return df[front + present]


def merge_taxmyphage_summary_into_tsv(
    *,
    data_tsv: Path,
    summary_tsv: Path,
    out_tsv: Optional[Path] = None,
) -> Dict[str, object]:
    # Load the INPHARED table and TaxMyPhage summary, then align them on
    # canonical accession IDs so reruns with versioned accessions still merge.
    df = pd.read_csv(data_tsv, sep="\t", dtype=str, low_memory=False)
    summary = pd.read_csv(summary_tsv, sep="\t", dtype=str, low_memory=False)

    if "Accession" not in df.columns:
        raise ValueError("INPHARED data TSV must contain an Accession column")
    if "Genome" not in summary.columns:
        raise ValueError("TaxMyPhage summary TSV must contain a Genome column")

    df["Accession"] = df["Accession"].astype(str).map(canonical_accession)
    summary["Genome"] = summary["Genome"].astype(str).map(canonical_accession)
    summary = summary.drop_duplicates(subset=["Genome"], keep="last").set_index("Genome")

    shared = sorted(set(df["Accession"]) & set(summary.index))
    for field in TAXMYPHAGE_TAXONOMY_FIELDS:
        target_col = f"taxmyphage_{field}"
        if target_col not in df.columns:
            df[target_col] = pd.NA

    df["taxmyphage_Lowest Taxa"] = df.get("taxmyphage_Lowest Taxa", pd.Series([pd.NA] * len(df)))
    if "taxmyphage run" not in df.columns:
        df["taxmyphage run"] = pd.NA

    # Only rows present in both tables are updated; unmatched INPHARED rows are
    # left untouched so partial TaxMyPhage runs can still be merged safely.
    for acc in shared:
        row = summary.loc[acc]
        for field in TAXMYPHAGE_TAXONOMY_FIELDS:
            df.loc[df["Accession"] == acc, f"taxmyphage_{field}"] = normalize_taxmyphage_value(row.get(field, "Unclassified"))

        lowest = "Unclassified"
        for field in ("Genus", "Subfamily", "Family", "Order", "Class", "Phylum", "Kingdom", "Realm"):
            value = normalize_taxmyphage_value(row.get(field, "Unclassified"))
            if value != "Unclassified":
                lowest = value
                break
        df.loc[df["Accession"] == acc, "taxmyphage_Lowest Taxa"] = lowest
        df.loc[df["Accession"] == acc, "taxmyphage run"] = "1"

    df = reorder_legacy_status_columns(df)
    out_path = out_tsv or data_tsv
    df.to_csv(out_path, sep="\t", index=False)
    return {"out_tsv": out_path, "merged_accessions": shared}


def run_taxmyphage_and_merge_stage(
    *,
    outdir: Path,
    date: str,
    input_fasta: Optional[Path],
    data_tsv: Optional[Path],
    taxmyphage_bin: str,
    threads: int,
    no_figures: bool,
    force: bool,
) -> Dict[str, object]:
    """Run TaxMyPhage on the selected FASTA and merge its summary back into export outputs."""
    if shutil.which(taxmyphage_bin) is None:
        raise FileNotFoundError(f"TaxMyPhage executable not found in PATH or not executable: {taxmyphage_bin}")

    outdir = outdir.resolve()
    input_fasta = (input_fasta or (outdir / f"{date}_genomes_new_to_genomesdb.fa")).resolve()
    primary_data_tsv = (outdir / f"{date}_data.tsv").resolve()
    extra_data_tsv = data_tsv.resolve() if data_tsv else None
    summary_dir = outdir / "taxmyphage_results"
    summary_tsv = summary_dir / "Summary_taxonomy.tsv"
    merge_targets = [primary_data_tsv]
    if extra_data_tsv and extra_data_tsv not in merge_targets:
        merge_targets.append(extra_data_tsv)

    data_no_refseq = (outdir / f"{date}_data_excluding_refseq.tsv").resolve()
    if data_no_refseq.exists() and data_no_refseq not in merge_targets:
        merge_targets.append(data_no_refseq)

    if not input_fasta.exists():
        raise FileNotFoundError(f"TaxMyPhage input FASTA not found: {input_fasta}")
    for target in merge_targets:
        if not target.exists():
            raise FileNotFoundError(f"INPHARED data TSV not found for TaxMyPhage merge: {target}")
    if threads < 1:
        raise ValueError("TaxMyPhage threads must be at least 1")

    query_count = sum(1 for _ in SeqIO.parse(str(input_fasta), "fasta"))
    if query_count == 0:
        eprint(f"[INFO] TaxMyPhage input FASTA is empty, skipping run and merge: {input_fasta}")
        return {"input_fasta": input_fasta, "data_tsv": primary_data_tsv, "summary_tsv": summary_tsv, "merged_accessions": []}

    if summary_dir.exists():
        if force:
            shutil.rmtree(summary_dir)
        elif any(summary_dir.iterdir()):
            raise FileExistsError(
                f"TaxMyPhage output directory already exists and is not empty, use --force to rerun: {summary_dir}"
            )

    cmd = [taxmyphage_bin, "run"]
    if no_figures:
        cmd.append("--no-figures")
    cmd.extend(["-i", str(input_fasta), "-t", str(threads)])

    eprint("[INFO] Running TaxMyPhage:")
    eprint("  " + " ".join(cmd))
    result = subprocess.run(cmd, check=False, cwd=outdir)
    if result.returncode != 0:
        raise RuntimeError(f"TaxMyPhage command failed with exit code {result.returncode}")
    if not summary_tsv.exists():
        raise FileNotFoundError(f"TaxMyPhage summary TSV not found after run: {summary_tsv}")

    merge_state = merge_taxmyphage_summary_into_tsv(data_tsv=primary_data_tsv, summary_tsv=summary_tsv)
    for target in merge_targets[1:]:
        merge_taxmyphage_summary_into_tsv(data_tsv=target, summary_tsv=summary_tsv)

    eprint(f"[INFO] TaxMyPhage merged into data TSV for accessions: {len(merge_state['merged_accessions'])}")
    return {
        "input_fasta": input_fasta,
        "data_tsv": primary_data_tsv,
        "extra_data_tsv": extra_data_tsv,
        "summary_tsv": summary_tsv,
        "merged_accessions": merge_state["merged_accessions"],
    }


def run_checkv_stage(
    *,
    outdir: Path,
    date: str,
    input_fasta: Optional[Path],
    previous_data_present: bool,
    checkv_bin: str,
    database: Optional[str],
    threads: int,
    remove_tmp: bool,
    force: bool,
) -> Dict[str, object]:
    # Without previous data, run CheckV on the full accepted genome FASTA.
    # With previous data, default to the incremental FASTA of genomes that are
    # new relative to the local GenomesDB cache.
    if shutil.which(checkv_bin) is None:
        raise FileNotFoundError(f"CheckV executable not found in PATH or not executable: {checkv_bin}")

    outdir = outdir.resolve()
    default_input = outdir / (f"{date}_genomes_new_to_genomesdb.fa" if previous_data_present else f"{date}_genomes.fa")
    input_fasta = (input_fasta or default_input).resolve()
    if not input_fasta.exists():
        raise FileNotFoundError(f"CheckV input FASTA not found: {input_fasta}")
    if threads < 1:
        raise ValueError("CheckV threads must be at least 1")

    db_path = str(Path(database or DEFAULT_CHECKV_DATABASE).expanduser())
    if not Path(db_path).exists():
        raise FileNotFoundError(f"CheckV database path not found: {db_path}")

    query_count = sum(1 for _ in SeqIO.parse(str(input_fasta), "fasta"))
    if query_count == 0:
        eprint(f"[INFO] CheckV input FASTA is empty, skipping run: {input_fasta}")
        return {"input_fasta": input_fasta, "database": db_path, "output_dir": outdir / "checkv_end_to_end"}

    checkv_outdir = outdir / "checkv_end_to_end"
    if checkv_outdir.exists():
        if force:
            shutil.rmtree(checkv_outdir)
        elif any(checkv_outdir.iterdir()):
            raise FileExistsError(
                f"CheckV output directory already exists and is not empty, use --force to rerun: {checkv_outdir}"
            )
    checkv_outdir.mkdir(parents=True, exist_ok=True)

    cmd = [checkv_bin, "end_to_end", "-d", db_path, str(input_fasta), str(checkv_outdir), "-t", str(threads)]
    if remove_tmp:
        cmd.append("--remove_tmp")

    eprint("[INFO] Running CheckV:")
    eprint("  " + " ".join(cmd))
    result = subprocess.run(cmd, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"CheckV command failed with exit code {result.returncode}")
    summary_tsv = checkv_outdir / "quality_summary.tsv"
    if not summary_tsv.exists():
        raise FileNotFoundError(f"CheckV quality summary TSV not found after run: {summary_tsv}")

    data_tsv = outdir / f"{date}_data.tsv"
    if data_tsv.exists():
        merge_checkv_summary_into_tsv(data_tsv=data_tsv, summary_tsv=summary_tsv)

    data_no_refseq = outdir / f"{date}_data_excluding_refseq.tsv"
    if data_no_refseq.exists():
        merge_checkv_summary_into_tsv(data_tsv=data_no_refseq, summary_tsv=summary_tsv)

    return {"input_fasta": input_fasta, "database": db_path, "output_dir": checkv_outdir, "summary_tsv": summary_tsv}


def merge_checkv_summary_into_tsv(*, data_tsv: Path, summary_tsv: Path, out_tsv: Optional[Path] = None) -> Dict[str, object]:
    # Merge CheckV columns into an existing exported TSV without rebuilding the
    # whole dataset. This keeps the export stage independent from CheckV.
    df = pd.read_csv(data_tsv, sep="\t", dtype=str, low_memory=False)
    summary = pd.read_csv(summary_tsv, sep="\t", dtype=str, low_memory=False)

    if "Accession" not in df.columns:
        raise ValueError("INPHARED data TSV must contain an Accession column")
    if "contig_id" not in summary.columns:
        raise ValueError("CheckV quality summary TSV must contain a contig_id column")

    df["Accession"] = df["Accession"].astype(str).map(canonical_accession)
    summary["contig_id"] = summary["contig_id"].astype(str).map(canonical_accession)
    summary = summary.drop_duplicates(subset=["contig_id"], keep="last").set_index("contig_id")

    merge_columns = [c for c in summary.columns if c not in CHECKV_MERGE_EXCLUDE_COLUMNS]
    shared = sorted(set(df["Accession"]) & set(summary.index))

    for col in merge_columns:
        target = f"checkv_{col}"
        if target not in df.columns:
            df[target] = pd.NA
    if "checkVrun" not in df.columns:
        df["checkVrun"] = pd.NA

    # Update only overlapping accessions and preserve pre-existing rows/columns.
    for acc in shared:
        row = summary.loc[acc]
        for col in merge_columns:
            df.loc[df["Accession"] == acc, f"checkv_{col}"] = row.get(col, pd.NA)
        df.loc[df["Accession"] == acc, "checkVrun"] = "1"

    df = reorder_legacy_status_columns(df)
    out_path = out_tsv or data_tsv
    df.to_csv(out_path, sep="\t", index=False)
    return {"out_tsv": out_path, "merged_accessions": shared, "merged_columns": [f"checkv_{c}" for c in merge_columns]}


def has_text_value(value: object) -> bool:
    """Return whether a table value contains a non-empty annotation."""
    if value is None or pd.isna(value):
        return False
    text = str(value).strip()
    return bool(text) and text.lower() not in {"nan", "none", "<na>"}


def merge_prior_annotation_data_into_tsv(
    *,
    data_tsv: Path,
    previous_data_tsv: Path,
    column_prefix: str,
    status_column: str,
    out_tsv: Optional[Path] = None,
    overwrite: bool = False,
) -> Dict[str, object]:
    """Copy prior annotation columns into a current INPHARED table by accession.

    Empty source values never replace target values. By default existing target
    annotations are also preserved, making this safe after a clean export.
    """
    df = pd.read_csv(data_tsv, sep="\t", dtype=str, low_memory=False)
    previous = pd.read_csv(previous_data_tsv, sep="\t", dtype=str, low_memory=False)
    if "Accession" not in df.columns or "Accession" not in previous.columns:
        raise ValueError("Both current and previous data TSVs must contain an Accession column")

    merge_columns = [
        column for column in previous.columns
        if column.startswith(column_prefix) or column == status_column
    ]
    if not merge_columns:
        raise ValueError(
            f"Previous data TSV contains no {column_prefix}* columns or {status_column!r} status column"
        )

    df["Accession"] = df["Accession"].astype(str).map(canonical_accession)
    previous["Accession"] = previous["Accession"].astype(str).map(canonical_accession)
    previous = previous.drop_duplicates(subset=["Accession"], keep="last").set_index("Accession")
    shared = sorted(set(df["Accession"]) & set(previous.index))
    merged_accessions: set[str] = set()
    copied_columns: List[str] = []

    for column in merge_columns:
        if column not in df.columns:
            df[column] = pd.NA
        source_values = df["Accession"].map(previous[column])
        source_present = source_values.map(has_text_value)
        target_present = df[column].map(has_text_value)
        update = source_present & (overwrite | ~target_present)
        if update.any():
            df.loc[update, column] = source_values.loc[update]
            merged_accessions.update(df.loc[update, "Accession"])
            copied_columns.append(column)

    df = reorder_legacy_status_columns(df)
    out_path = out_tsv or data_tsv
    df.to_csv(out_path, sep="\t", index=False)
    return {
        "out_tsv": out_path,
        "shared_accessions": shared,
        "merged_accessions": sorted(merged_accessions),
        "merged_columns": copied_columns,
    }


def merge_prior_checkv_data_into_tsv(
    *, data_tsv: Path, previous_data_tsv: Path, out_tsv: Optional[Path] = None, overwrite: bool = False
) -> Dict[str, object]:
    """Copy prior CheckV columns and status into a current data TSV."""
    return merge_prior_annotation_data_into_tsv(
        data_tsv=data_tsv,
        previous_data_tsv=previous_data_tsv,
        column_prefix="checkv_",
        status_column="checkVrun",
        out_tsv=out_tsv,
        overwrite=overwrite,
    )


def merge_prior_taxmyphage_data_into_tsv(
    *, data_tsv: Path, previous_data_tsv: Path, out_tsv: Optional[Path] = None, overwrite: bool = False
) -> Dict[str, object]:
    """Copy prior TaxMyPhage columns and status into a current data TSV."""
    return merge_prior_annotation_data_into_tsv(
        data_tsv=data_tsv,
        previous_data_tsv=previous_data_tsv,
        column_prefix="taxmyphage_",
        status_column="taxmyphage run",
        out_tsv=out_tsv,
        overwrite=overwrite,
    )


def merge_phatyp_summary_into_tsv(
    *,
    data_tsv: Path,
    summary_tsv: Path,
    out_tsv: Optional[Path] = None,
    overwrite: bool = False,
) -> Dict[str, object]:
    """Merge PhaBOX PhaTYP lifestyle predictions into an INPHARED data table."""
    df = pd.read_csv(data_tsv, sep="\t", dtype=str, low_memory=False)
    summary = pd.read_csv(summary_tsv, sep="\t", dtype=str, low_memory=False)
    if "Accession" not in df.columns:
        raise ValueError("INPHARED data TSV must contain an Accession column")
    if "Accession" not in summary.columns:
        raise ValueError("PhaTYP prediction TSV must contain an Accession column")

    df["Accession"] = df["Accession"].astype(str).map(canonical_accession)
    summary["Accession"] = summary["Accession"].astype(str).map(canonical_accession)
    summary = summary.drop_duplicates(subset=["Accession"], keep="last").set_index("Accession")

    source_lifestyle = "TYPE" if "TYPE" in summary.columns else "Lifestyle"
    if source_lifestyle not in summary.columns:
        raise ValueError("PhaTYP prediction TSV must contain TYPE or Lifestyle column")
    for column in ("phatyp_lifestyle", "phatyp_score", "phatyp_length", "phatyp run"):
        if column not in df.columns:
            df[column] = pd.NA

    shared = sorted(set(df["Accession"]) & set(summary.index))
    merged: List[str] = []
    for acc in shared:
        row_mask = df["Accession"] == acc
        existing = df.loc[row_mask, "phatyp_lifestyle"].iloc[0]
        if not overwrite and has_text_value(existing):
            continue
        row = summary.loc[acc]
        df.loc[row_mask, "phatyp_lifestyle"] = row.get(source_lifestyle, pd.NA)
        df.loc[row_mask, "phatyp_score"] = row.get("PhaTYPScore", pd.NA)
        df.loc[row_mask, "phatyp_length"] = row.get("Length", pd.NA)
        df.loc[row_mask, "phatyp run"] = "1"
        merged.append(acc)

    df = reorder_legacy_status_columns(df)
    out_path = out_tsv or data_tsv
    df.to_csv(out_path, sep="\t", index=False)
    return {"out_tsv": out_path, "merged_accessions": merged}


def prepare_phatyp_input_fasta(
    *,
    data_tsv: Path,
    genomesdb: Path,
    outdir: Path,
    date: str,
    force: bool,
) -> Path:
    """Write FASTA for PhaTYP, defaulting to rows without a lifestyle call."""
    return prepare_missing_annotation_input_fasta(
        data_tsv=data_tsv,
        genomesdb=genomesdb,
        outdir=outdir,
        date=date,
        result_column="phatyp_lifestyle",
        output_suffix="phatyp",
        tool_name="PhaTYP",
        force=force,
    )


def prepare_missing_annotation_input_fasta(
    *,
    data_tsv: Path,
    genomesdb: Path,
    outdir: Path,
    date: str,
    result_column: str,
    output_suffix: str,
    tool_name: str,
    force: bool,
) -> Path:
    """Write a FASTA of rows lacking a named annotation result column."""
    df = pd.read_csv(data_tsv, sep="\t", dtype=str, low_memory=False)
    if "Accession" not in df.columns:
        raise ValueError("INPHARED data TSV must contain an Accession column")
    if force or result_column not in df.columns:
        selected = df["Accession"].astype(str).tolist()
    else:
        selected = df.loc[
            ~df[result_column].map(has_text_value), "Accession"
        ].astype(str).tolist()
    selected = list(dict.fromkeys(canonical_accession(acc) for acc in selected))
    subset_path = outdir / f"{date}_genomes_missing_{output_suffix}.fa"
    subset_state = write_accession_fasta_subset(
        accessions=selected,
        genomesdb=genomesdb,
        output_fasta=subset_path,
    )
    if subset_state["missing_fastas"]:
        eprint(f"[WARNING] Accessions missing GenomesDB FASTA for {tool_name} input: {len(subset_state['missing_fastas'])}")
    eprint(f"[INFO] {tool_name} input genomes selected: {subset_state['written']}")
    return subset_path


def run_phatyp_and_merge_stage(
    *,
    outdir: Path,
    date: str,
    input_fasta: Path,
    phabox_bin: str,
    database: Optional[str],
    threads: int,
    force: bool,
) -> Dict[str, object]:
    """Run PhaBOX PhaTYP and merge its lifestyle calls into export tables."""
    if shutil.which(phabox_bin) is None:
        raise FileNotFoundError(f"PhaBOX executable not found in PATH or not executable: {phabox_bin}")
    if not input_fasta.exists():
        raise FileNotFoundError(f"PhaTYP input FASTA not found: {input_fasta}")
    if threads < 1:
        raise ValueError("PhaTYP threads must be at least 1")
    db_path = Path(database or DEFAULT_PHABOX_DATABASE).expanduser()
    if not db_path.exists():
        raise FileNotFoundError(f"PhaBOX database path not found: {db_path}")

    outdir = outdir.resolve()
    result_dir = outdir / "phatyp_results"
    summary_tsv = result_dir / "final_prediction" / "phatyp_prediction.tsv"
    query_count = sum(1 for _ in SeqIO.parse(str(input_fasta), "fasta"))
    if query_count == 0:
        eprint(f"[INFO] PhaTYP input FASTA is empty, skipping run and merge: {input_fasta}")
        return {"input_fasta": input_fasta, "output_dir": result_dir, "summary_tsv": summary_tsv, "merged_accessions": []}
    if result_dir.exists():
        if force:
            shutil.rmtree(result_dir)
        elif any(result_dir.iterdir()):
            raise FileExistsError(f"PhaTYP output directory already exists and is not empty, use --force to rerun: {result_dir}")

    cmd = [phabox_bin, "--task", "phatyp", "--contigs", str(input_fasta), "--outpth", str(result_dir), "--dbdir", str(db_path), "--threads", str(threads)]
    eprint("[INFO] Running PhaBOX PhaTYP:")
    eprint("  " + " ".join(cmd))
    result = subprocess.run(cmd, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"PhaBOX PhaTYP command failed with exit code {result.returncode}")
    if not summary_tsv.exists():
        raise FileNotFoundError(f"PhaTYP prediction TSV not found after run: {summary_tsv}")

    merge_targets = [outdir / f"{date}_data.tsv", outdir / f"{date}_data_excluding_refseq.tsv"]
    merge_state: Optional[Dict[str, object]] = None
    for target in merge_targets:
        if target.exists():
            state = merge_phatyp_summary_into_tsv(
                data_tsv=target, summary_tsv=summary_tsv, overwrite=force
            )
            if merge_state is None:
                merge_state = state
    return {
        "input_fasta": input_fasta,
        "database": db_path,
        "output_dir": result_dir,
        "summary_tsv": summary_tsv,
        "merged_accessions": (merge_state or {"merged_accessions": []})["merged_accessions"],
    }


def merge_phageleads_summary_into_tsv(
    *,
    data_tsv: Path,
    summary_tsv: Path,
    out_tsv: Optional[Path] = None,
    overwrite: bool = False,
) -> Dict[str, object]:
    """Merge PhageLeads parallel lifestyle summaries into an INPHARED table."""
    df = pd.read_csv(data_tsv, sep="\t", dtype=str, low_memory=False)
    summary = pd.read_csv(summary_tsv, sep="\t", dtype=str, low_memory=False)
    if "Accession" not in df.columns:
        raise ValueError("INPHARED data TSV must contain an Accession column")
    required = {"phage", "lifestyle", "problematic_genes"}
    missing = required - set(summary.columns)
    if missing:
        raise ValueError(f"PhageLeads summary TSV missing columns: {', '.join(sorted(missing))}")

    df["Accession"] = df["Accession"].astype(str).map(canonical_accession)
    # The parallel PhageLeads helper receives the whole FASTA title, whereas
    # INPHARED stores the accession as the first whitespace-delimited token.
    summary["phage"] = summary["phage"].astype(str).map(
        lambda header: canonical_accession(header.split(None, 1)[0])
    )
    summary = summary.drop_duplicates(subset=["phage"], keep="last").set_index("phage")
    for column in ("phageleads_lifestyle", "phageleads_problematic_genes", "phageleads run"):
        if column not in df.columns:
            df[column] = pd.NA

    merged: List[str] = []
    for acc in sorted(set(df["Accession"]) & set(summary.index)):
        row_mask = df["Accession"] == acc
        existing = df.loc[row_mask, "phageleads_lifestyle"].iloc[0]
        if not overwrite and has_text_value(existing):
            continue
        row = summary.loc[acc]
        df.loc[row_mask, "phageleads_lifestyle"] = row["lifestyle"]
        df.loc[row_mask, "phageleads_problematic_genes"] = row["problematic_genes"]
        df.loc[row_mask, "phageleads run"] = "1"
        merged.append(acc)

    df = reorder_legacy_status_columns(df)
    out_path = out_tsv or data_tsv
    df.to_csv(out_path, sep="\t", index=False)
    return {"out_tsv": out_path, "merged_accessions": merged}


def run_phageleads_and_merge_stage(
    *,
    outdir: Path,
    date: str,
    input_fasta: Path,
    phageleads_script: str,
    python_bin: str,
    jobs: int,
    include_abricate: bool,
    force: bool,
) -> Dict[str, object]:
    """Run PhageLeads' parallel summary script and merge its results."""
    script_path = Path(phageleads_script).expanduser()
    if not script_path.is_file():
        raise FileNotFoundError(f"PhageLeads parallel script not found: {script_path}")
    if shutil.which(python_bin) is None:
        raise FileNotFoundError(f"Python executable not found in PATH: {python_bin}")
    if not input_fasta.exists():
        raise FileNotFoundError(f"PhageLeads input FASTA not found: {input_fasta}")
    if jobs < 1:
        raise ValueError("PhageLeads jobs must be at least 1")

    outdir = outdir.resolve()
    result_dir = outdir / "phageleads_results"
    summary_tsv = result_dir / "phageleads_summary.tsv"
    query_count = sum(1 for _ in SeqIO.parse(str(input_fasta), "fasta"))
    if query_count == 0:
        eprint(f"[INFO] PhageLeads input FASTA is empty, skipping run and merge: {input_fasta}")
        return {"input_fasta": input_fasta, "output_dir": result_dir, "summary_tsv": summary_tsv, "merged_accessions": []}
    if result_dir.exists():
        if force:
            shutil.rmtree(result_dir)
        elif any(result_dir.iterdir()):
            raise FileExistsError(f"PhageLeads output directory already exists and is not empty, use --force to rerun: {result_dir}")
    result_dir.mkdir(parents=True, exist_ok=True)

    cmd = [python_bin, str(script_path), "-f", str(input_fasta), "-o", str(summary_tsv), "-j", str(jobs)]
    if not include_abricate:
        cmd.append("-L")
    eprint("[INFO] Running PhageLeads:")
    eprint("  " + " ".join(cmd))
    result = subprocess.run(cmd, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"PhageLeads command failed with exit code {result.returncode}")
    if not summary_tsv.exists():
        raise FileNotFoundError(f"PhageLeads summary TSV not found after run: {summary_tsv}")

    merge_state: Optional[Dict[str, object]] = None
    for target in (outdir / f"{date}_data.tsv", outdir / f"{date}_data_excluding_refseq.tsv"):
        if target.exists():
            state = merge_phageleads_summary_into_tsv(
                data_tsv=target, summary_tsv=summary_tsv, overwrite=force
            )
            if merge_state is None:
                merge_state = state
    return {
        "input_fasta": input_fasta,
        "output_dir": result_dir,
        "summary_tsv": summary_tsv,
        "merged_accessions": (merge_state or {"merged_accessions": []})["merged_accessions"],
    }


# ----------------------------
# CLI / main pipeline
# ----------------------------

def parse_args() -> argparse.Namespace:
    """Parse arguments for the full staged pipeline entrypoint."""
    p = argparse.ArgumentParser(description="INPHARED Generation).")
    p.add_argument("--outdir", default=None, help="Output directory. Default: inphared_<DATE> (UTC).")
    p.add_argument("--genomesdb", default="GenomesDB", help="Directory for per-genome FASTA/Prokka outputs.")
    p.add_argument("--gb", default=None, help="Path to existing GenBank (.gb/.gbk). Will be symlinked into outdir.")
    p.add_argument("--include", default="inclusion_list.txt", help="Inclusion list file (one accession per line). Default: inclusion_list.txt")
    p.add_argument("--exclude", default="exclusion_list.txt", help="Exclusion list file (one accession per line). Default: exclusion_list.txt")
    p.add_argument("--previous-data-tsv", default=None, help="Previous run *_data.tsv. If set, Prokka runs only for accessions not present in its Accession column.")
    p.add_argument("--previous-genomes-fasta", default=None, help="Previous run *_genomes.fa or *_genomes.fa.gz used to retain carried-forward sequences absent from GenomesDB. Default: detect beside --previous-data-tsv.")
    p.add_argument("--cpus", type=int, default=4, help="Threads per Prokka run. Default 4.")
    p.add_argument("--jobs", type=int, default=1, help="Number of genomes to run Prokka on concurrently. Default 1.")
    p.add_argument("--no-prokka", action="store_true", help="Do not run Prokka (tables use existing outputs if present).")
    p.add_argument("--no-annotation", action="store_true", help="Run Prokka with --noanno (gene calling only).")
    p.add_argument("--make-mash", action="store_true", help="Create MASH sketch from filtered genomes.")
    p.add_argument("--run-checkv", action="store_true", help="Run CheckV after export and merge checkv_* columns into the data TSV.")
    p.add_argument("--checkv-input-fasta", default=None, help="Optional FASTA to send to CheckV. Default: outdir/<DATE>_genomes.fa if no previous data, otherwise outdir/<DATE>_genomes_new_to_previous_data_for_checkv.fa")
    p.add_argument("-d", "--checkv-database", default=DEFAULT_CHECKV_DATABASE, help=f"CheckV database path. Default: {DEFAULT_CHECKV_DATABASE}")
    p.add_argument("--checkv-threads", type=int, default=12, help="Threads to pass to CheckV. Default 12.")
    p.add_argument("--checkv-remove-tmp", action="store_true", help="Pass --remove_tmp to CheckV.")
    p.add_argument("--checkv-bin", default="checkv", help="Path to CheckV executable. Default: checkv")
    p.add_argument("--run-taxmyphage", action="store_true", help="Run TaxMyPhage after export and merge taxmyphage_* columns into the data TSV.")
    p.add_argument("--taxmyphage-input-fasta", default=None, help="Optional FASTA to send to TaxMyPhage. Default: outdir/<DATE>_genomes.fa if no previous data, otherwise outdir/<DATE>_genomes_new_to_previous_data_for_taxmyphage.fa")
    p.add_argument("--taxmyphage-data-tsv", default=None, help="Optional extra data TSV to also merge TaxMyPhage results into. The export run still updates outdir/<DATE>_data.tsv.")
    p.add_argument("--taxmyphage-bin", default="taxmyphage", help="Path to TaxMyPhage executable. Default: taxmyphage")
    p.add_argument("--taxmyphage-threads", type=int, default=12, help="Threads to pass to TaxMyPhage. Default 12.")
    p.add_argument("--taxmyphage-figures", action="store_true", help="Allow TaxMyPhage to generate figures. Default is off.")
    p.add_argument("--force", action="store_true", help="Overwrite output files for this run (not GenomesDB/prokka dirs).")
    p.add_argument("--verbose", action="store_true", help="Verbose debugging (enables icecream if installed).")
    return p.parse_args()


def build_database_from_genbank(
    *,
    args: argparse.Namespace,
    date: str,
    outdir: Path,
    genomesdb: Path,
    ic=None,
) -> Dict[str, object]:
    # Stage 1 materializes every reusable file derived directly from the
    # GenBank input: accepted-record outputs, combined FASTAs, per-genome
    # FASTAs, and the accepted-manifest used by later stages.
    include_path = resolve_input_path(Path(args.include)) if args.include else None
    exclude_path = resolve_input_path(Path(args.exclude)) if args.exclude else None
    include_accs = read_list_file(include_path) if include_path else []
    exclude_accs = set(canonical_accession(x) for x in (read_list_file(exclude_path) if exclude_path else []))

    phagedb_gb = outdir / f"{date}_phages_downloaded_from_genbank.gb"
    accepted_gb = outdir / f"{date}_accepted_genomes.gb"
    fasta_all = outdir / f"{date}_genomes.fa"
    fasta_no_refseq = outdir / f"{date}_genomes_excluding_refseq.fa"
    fasta_new_to_genomesdb = outdir / f"{date}_genomes_new_to_genomesdb.fa"
    log_file = outdir / f"{date}.log"
    accepted_tsv = outdir / f"{date}_accepted_accessions.tsv"
    accepted_manifest = outdir / f"{date}_accepted_manifest.tsv"

    outputs_to_overwrite = [accepted_gb, fasta_all, fasta_no_refseq, fasta_new_to_genomesdb, log_file, accepted_tsv, accepted_manifest]
    if args.force:
        for f in outputs_to_overwrite:
            if f.exists() or f.is_symlink():
                f.unlink()

    # Acquire GenBank file
    existing_phagedb_gb = phagedb_gb.exists() or phagedb_gb.is_symlink()
    if args.gb:
        gb_src = Path(args.gb).expanduser()
        if not gb_src.exists():
            raise FileNotFoundError(f"--gb file not found: {gb_src}")
        missing_include_accs: List[str] = []
        if include_accs:
            source_accessions = read_accessions_from_genbank(gb_src)
            missing_include_accs = [
                canonical_accession(acc)
                for acc in include_accs
                if canonical_accession(acc) not in source_accessions
            ]

        if missing_include_accs:
            for tool in ("esearch", "efetch", "efilter"):
                if not which(tool):
                    raise FileNotFoundError(
                        f"Required tool not found in PATH: {tool} (needed to supplement missing inclusion accessions)."
                    )
            esearch = which("esearch") or "esearch"
            efilter = which("efilter") or "efilter"
            efetch = which("efetch") or "efetch"
            missing_gb = outdir / f"{date}_missing_inclusion_accessions.gb"
            eprint(
                "[INFO] Supplementing provided GenBank with inclusion accessions "
                f"missing from --gb ({len(missing_include_accs)}): {', '.join(missing_include_accs)}"
            )
            download_genbank_edirect(
                missing_include_accs,
                missing_gb,
                esearch=esearch,
                efilter=efilter,
                efetch=efetch,
                add_phg_div=False,
            )
            if phagedb_gb.exists() or phagedb_gb.is_symlink():
                phagedb_gb.unlink()
            with gb_src.open("rb") as src_fh, missing_gb.open("rb") as extra_fh, phagedb_gb.open("wb") as out_fh:
                shutil.copyfileobj(src_fh, out_fh)
                shutil.copyfileobj(extra_fh, out_fh)
            missing_gb.unlink()
            eprint(f"[INFO] Using supplemented GenBank file: {phagedb_gb}")
        else:
            safe_symlink(gb_src, phagedb_gb)
            eprint(f"[INFO] Using existing GenBank file (symlinked): {phagedb_gb}")
    elif existing_phagedb_gb and not args.force:
        eprint(f"[INFO] Reusing existing GenBank file: {phagedb_gb}")
    else:
        for tool in ("esearch", "efetch", "efilter"):
            if not which(tool):
                raise FileNotFoundError(
                    f"Required tool not found in PATH: {tool} (needed for download). Provide --gb to skip download."
                )
        esearch = which("esearch") or "esearch"
        efilter = which("efilter") or "efilter"
        efetch = which("efetch") or "efetch"
        eprint(f"[INFO] Downloading GenBank to {phagedb_gb} ...")
        download_genbank_edirect(include_accs, phagedb_gb, esearch=esearch, efilter=efilter, efetch=efetch, add_phg_div=True)

    # Parse the full GenBank once, then split records into accepted genomes and
    # the subset that is genuinely new to the local GenomesDB cache.
    eprint(f"[INFO] Parsing GenBank: {phagedb_gb}")
    records = list(SeqIO.parse(str(phagedb_gb), "genbank"))
    preexisting_fasta_accessions = {
        acc for acc, paths in build_genomesdb_index(genomesdb).items() if "fasta" in paths
    }

    accepted: List[SeqRecord] = []
    new_to_genomesdb: List[SeqRecord] = []
    seen = set()

    with log_file.open("w", encoding="utf-8") as log:
        for rec in tqdm(records, desc="Filtering GenBank", unit="record"):
            acc_raw = rec.annotations.get("accessions", [rec.id])[0]
            acc = canonical_accession(str(acc_raw))
            if acc in seen:
                continue
            seen.add(acc)

            if acc in exclude_accs:
                log.write(f"{acc}\texclusion\n")
                continue

            if passes_filter(rec, exclude_accs):
                accepted.append(rec)
                if acc not in preexisting_fasta_accessions:
                    new_to_genomesdb.append(rec)
                log.write(f"{acc}\taccepted\n")

    eprint(f"[INFO] Accepted genomes: {len(accepted)}")

    with accepted_tsv.open("w", encoding="utf-8") as out:
        out.write("Accession\n")
        for rec in accepted:
            acc_raw = rec.annotations.get("accessions", [rec.id])[0]
            out.write(f"{canonical_accession(str(acc_raw))}\n")

    with accepted_gb.open("w", encoding="utf-8") as out:
        SeqIO.write(accepted, out, "genbank")

    with fasta_new_to_genomesdb.open("w", encoding="utf-8") as out:
        for rec in new_to_genomesdb:
            try:
                SeqIO.write([rec], out, "fasta")
            except UndefinedSequenceError:
                continue

    manifest_rows = build_manifest_rows(accepted, genomesdb)
    pd.DataFrame(manifest_rows).to_csv(accepted_manifest, sep="\t", index=False)

    # The combined FASTAs are used downstream, while the per-accession FASTAs
    # provide stable inputs for Prokka and other incremental tools.
    eprint("[INFO] Writing FASTA outputs and GenomesDB/<acc>.fasta ...")
    bad_fasta: List[Dict[str, object]] = []

    with fasta_all.open("w", encoding="utf-8") as fa_all, fasta_no_refseq.open("w", encoding="utf-8") as fa_nr:
        for rec in tqdm(accepted, desc="Writing FASTA", unit="genome"):
            acc_raw = rec.annotations.get("accessions", [rec.id])[0]
            acc = canonical_accession(str(acc_raw))
            desc = getattr(rec, "description", "")
            src = rec.annotations.get("source_file", "") if hasattr(rec, "annotations") else ""

            try:
                SeqIO.write([rec], fa_all, "fasta")

                per_fa = genomesdb / f"{acc}.fasta"
                if per_fa.exists() and not args.force:
                    if args.verbose:
                        eprint(f"[INFO] FASTA exists, skipping per-accession FASTA: {per_fa}")
                else:
                    with per_fa.open("w", encoding="utf-8") as pf:
                        SeqIO.write([rec], pf, "fasta")

                if not is_refseq(acc):
                    SeqIO.write([rec], fa_nr, "fasta")

            except UndefinedSequenceError as e:
                msg = f"[WARNING] Skipping undefined sequence for accession={acc} source={src} desc={desc}"
                eprint(msg)
                if args.verbose and ic:
                    try:
                        ic(e)
                    except Exception:
                        pass
                bad_fasta.append({"accession": acc, "source_file": src, "description": desc, "error": str(e)})
                continue

    bad_path: Optional[Path] = None
    if bad_fasta:
        bad_path = outdir / "bad_fasta_sequences.tsv"
        pd.DataFrame(bad_fasta).to_csv(bad_path, sep="\t", index=False)
        eprint(f"[INFO] Wrote list of skipped undefined sequences to: {bad_path}")

    return {
        "accepted": accepted,
        "exclude_accs": exclude_accs,
        "phagedb_gb": phagedb_gb,
        "accepted_gb": accepted_gb,
        "fasta_all": fasta_all,
        "fasta_no_refseq": fasta_no_refseq,
        "fasta_new_to_genomesdb": fasta_new_to_genomesdb,
        "log_file": log_file,
        "accepted_tsv": accepted_tsv,
        "accepted_manifest": accepted_manifest,
        "bad_fasta_path": bad_path,
        "new_to_genomesdb_accessions": accepted_accessions_from_records(new_to_genomesdb),
    }


def run_prokka_stage(
    *,
    accepted_accessions: List[str],
    genomesdb: Path,
    jobs: int,
    cpus: int,
    no_annotation: bool,
    force: bool,
    previous_accessions: Optional[set[str]] = None,
    verbose: bool = False,
    ic=None,
) -> Dict[str, object]:
    # Build the candidate set from accepted accessions, then optionally shrink
    # it to genomes missing from the previous data table.
    if not which("prokka"):
        raise FileNotFoundError("prokka not found in PATH. Use --no-prokka to skip.")

    prokka = which("prokka") or "prokka"
    genomesdb_index = build_genomesdb_index(genomesdb)
    acc_list: List[str] = []
    for acc_raw in accepted_accessions:
        acc = canonical_accession(str(acc_raw))
        if previous_accessions is not None and acc in previous_accessions:
            continue
        if "fasta" in genomesdb_index.get(acc, {}):
            acc_list.append(acc)

    eprint(f"[INFO] Running Prokka in parallel: jobs={jobs}, cpus/genome={cpus}, no_annotation={no_annotation}")
    results: List[Tuple[str, int, str]] = []
    with cf.ProcessPoolExecutor(max_workers=jobs) as ex:
        futs = [
            ex.submit(run_prokka_one, prokka, genomesdb, acc, cpus, no_annotation, force)
            for acc in acc_list
        ]
        for fut in tqdm(cf.as_completed(futs), total=len(futs), desc="Prokka", unit="genome"):
            results.append(fut.result())

    failed = [r for r in results if r[1] != 0 and r[2] not in ("SKIP_EXISTS",)]
    skipped = [r for r in results if r[2] == "SKIP_EXISTS"]
    if previous_accessions is not None:
        eprint(f"[INFO] Prokka candidate genomes not in previous data TSV: {len(acc_list)}")
    eprint(f"[INFO] Prokka done. Failed: {len(failed)}")
    if verbose:
        eprint(f"[INFO] Prokka skipped existing outputs: {len(skipped)}")
    if failed:
        eprint("[WARNING] Example Prokka failure:\n  " + str(failed[0]))
        if ic:
            ic("prokka_failed_example", failed[0])

    return {"results": results, "failed": failed, "skipped": skipped, "accessions": acc_list}


def load_accepted_records_from_tsv(tsv_path: Path, gb_path: Path) -> List[SeqRecord]:
    """Recover accepted records from the older accession-list plus GenBank pair."""
    accepted_accs = read_list_file(tsv_path)
    accepted_set = {canonical_accession(x) for x in accepted_accs}
    records = list(SeqIO.parse(str(gb_path), "genbank"))
    accepted: List[SeqRecord] = []
    seen = set()
    for rec in records:
        acc_raw = rec.annotations.get("accessions", [rec.id])[0]
        acc = canonical_accession(str(acc_raw))
        if acc in seen:
            continue
        seen.add(acc)
        if acc in accepted_set:
            accepted.append(rec)
    return accepted


def write_merged_fastas(
    *,
    df: pd.DataFrame,
    genomesdb: Path,
    fasta_all: Path,
    fasta_no_refseq: Path,
    previous_genomes_fasta: Optional[Path] = None,
) -> Dict[str, object]:
    """Build combined FASTAs, retaining older sequences absent from GenomesDB.

    Incremental exports merge rows from a previous data table.  Some of those
    older accessions may no longer have a per-accession FASTA in the local
    GenomesDB cache, so use the previous release FASTA as a fallback.
    """
    genomesdb_index = build_genomesdb_index(genomesdb)
    written_all = 0
    written_no_refseq = 0
    recovered_from_previous = 0
    requested_accessions = [canonical_accession(acc) for acc in df["Accession"].astype(str).tolist()]
    requested_accession_set = set(requested_accessions)
    written_accessions: set[str] = set()

    fasta_all_tmp = fasta_all.with_name(f".{fasta_all.name}.tmp")
    fasta_no_refseq_tmp = fasta_no_refseq.with_name(f".{fasta_no_refseq.name}.tmp")
    for temporary_path in (fasta_all_tmp, fasta_no_refseq_tmp):
        temporary_path.unlink(missing_ok=True)

    try:
        with fasta_all_tmp.open("w", encoding="utf-8") as fa_all, fasta_no_refseq_tmp.open("w", encoding="utf-8") as fa_nr:
            for acc in requested_accessions:
                fasta_path = genomesdb_index.get(acc, {}).get("fasta")
                if fasta_path is None or not fasta_path.exists():
                    continue

                records = list(SeqIO.parse(str(fasta_path), "fasta"))
                if not records:
                    continue

                SeqIO.write(records, fa_all, "fasta")
                written_all += len(records)
                written_accessions.add(acc)

                if not is_refseq(acc):
                    SeqIO.write(records, fa_nr, "fasta")
                    written_no_refseq += len(records)

            if previous_genomes_fasta and previous_genomes_fasta.exists():
                open_previous = gzip.open if previous_genomes_fasta.suffix == ".gz" else open
                with open_previous(previous_genomes_fasta, "rt", encoding="utf-8") as previous_handle:
                    for record in SeqIO.parse(previous_handle, "fasta"):
                        acc = canonical_accession(record.id)
                        if acc not in requested_accession_set or acc in written_accessions:
                            continue
                        SeqIO.write(record, fa_all, "fasta")
                        written_all += 1
                        written_accessions.add(acc)
                        recovered_from_previous += 1
                        if not is_refseq(acc):
                            SeqIO.write(record, fa_nr, "fasta")
                            written_no_refseq += 1

        missing_fastas = [acc for acc in requested_accessions if acc not in written_accessions]
        if missing_fastas:
            sample = ", ".join(missing_fastas[:10])
            suffix = " ..." if len(missing_fastas) > 10 else ""
            raise FileNotFoundError(
                "Cannot create complete merged FASTAs; no sequence was found in "
                f"GenomesDB or the previous release for {len(missing_fastas)} accession(s): {sample}{suffix}"
            )

        fasta_all_tmp.replace(fasta_all)
        fasta_no_refseq_tmp.replace(fasta_no_refseq)
    finally:
        fasta_all_tmp.unlink(missing_ok=True)
        fasta_no_refseq_tmp.unlink(missing_ok=True)

    return {
        "written_all": written_all,
        "written_no_refseq": written_no_refseq,
        "missing_fastas": missing_fastas,
        "recovered_from_previous": recovered_from_previous,
    }


def discover_previous_genomes_fasta(previous_data_tsv: Optional[Path]) -> Optional[Path]:
    """Find the combined genome FASTA associated with a prior ``*_data.tsv``."""
    if not previous_data_tsv or not previous_data_tsv.name.endswith("_data.tsv"):
        return None
    fasta_name = previous_data_tsv.name.removesuffix("_data.tsv") + "_genomes.fa"
    fasta_path = previous_data_tsv.with_name(fasta_name)
    for candidate in (fasta_path, fasta_path.with_suffix(fasta_path.suffix + ".gz")):
        if candidate.exists():
            return candidate
    return None


def write_accession_fasta_subset(
    *,
    accessions: List[str],
    genomesdb: Path,
    output_fasta: Path,
) -> Dict[str, object]:
    # Materialize a FASTA for an explicit accession subset by reusing the
    # canonical per-accession FASTAs already stored in GenomesDB.
    genomesdb_index = build_genomesdb_index(genomesdb)
    seen: set[str] = set()
    written = 0
    missing_fastas: List[str] = []

    with output_fasta.open("w", encoding="utf-8") as out:
        for acc_raw in accessions:
            acc = canonical_accession(str(acc_raw))
            if not acc or acc in seen:
                continue
            seen.add(acc)

            fasta_path = genomesdb_index.get(acc, {}).get("fasta")
            if fasta_path is None or not fasta_path.exists():
                missing_fastas.append(acc)
                continue

            records = list(SeqIO.parse(str(fasta_path), "fasta"))
            if not records:
                missing_fastas.append(acc)
                continue

            SeqIO.write(records, out, "fasta")
            written += len(records)

    return {"output_fasta": output_fasta, "written": written, "missing_fastas": missing_fastas}


def export_outputs_stage(
    *,
    accepted: List[SeqRecord],
    date: str,
    outdir: Path,
    genomesdb: Path,
    make_mash: bool,
    force: bool,
    previous_data: Optional[pd.DataFrame] = None,
    previous_genomes_fasta: Optional[Path] = None,
) -> Dict[str, object]:
    # Stage 3 converts accepted genomes plus any previous data into the final
    # flat tables and downstream annotation exports consumed by other tools.
    fasta_all = outdir / f"{date}_genomes.fa"
    fasta_no_refseq = outdir / f"{date}_genomes_excluding_refseq.fa"
    mash_out = outdir / f"{date}_genomes.fa.msh"
    tsv_main = outdir / f"{date}_data.tsv"
    tsv_no_refseq = outdir / f"{date}_data_excluding_refseq.tsv"
    website_table = outdir / f"{date}_millardlab_website_table.txt"

    vcontact_map = outdir / f"{date}_vConTACT2_gene_to_genome.csv"
    vcontact_proteins = outdir / f"{date}_vConTACT2_proteins.faa"
    vcontact_genus = outdir / f"{date}_vConTACT2_genus_annotations.tsv"
    vcontact_sub = outdir / f"{date}_vConTACT2_subfamily_annotations.tsv"
    vcontact_family = outdir / f"{date}_vConTACT2_family_annotations.tsv"
    vcontact_lowest = outdir / f"{date}_vConTACT2_lowest_taxa_annotations.tsv"
    vcontact_host = outdir / f"{date}_vConTACT2_host_annotations.tsv"

    itol_genus = outdir / f"{date}_itol_genus_annotations.txt"
    itol_sub = outdir / f"{date}_itol_subfamily_annotations.txt"
    itol_family = outdir / f"{date}_itol_family_annotations.txt"
    itol_lowest = outdir / f"{date}_itol_lowest_taxa_annotations.txt"
    itol_host = outdir / f"{date}_itol_host_annotations.txt"
    itol_node = outdir / f"{date}_itol_node_label_annotations.txt"
    itol_length = outdir / f"{date}_itol_length_annotations.txt"

    eprint("[INFO] Building tables (Pandas) ...")
    new_rows: List[Dict[str, object]] = []

    v_rows_genus: List[Tuple[str, str, str, str]] = []
    v_rows_sub: List[Tuple[str, str, str, str]] = []
    v_rows_family: List[Tuple[str, str, str, str]] = []
    v_rows_lowest: List[Tuple[str, str, str, str]] = []
    v_rows_host: List[Tuple[str, str, str, str]] = []

    itol_items_genus: List[Tuple[str, str]] = []
    itol_items_sub: List[Tuple[str, str]] = []
    itol_items_family: List[Tuple[str, str]] = []
    itol_items_lowest: List[Tuple[str, str]] = []
    itol_items_host: List[Tuple[str, str]] = []
    itol_items_node: List[Tuple[str, str]] = []
    itol_items_length: List[Tuple[str, float]] = []
    genomesdb_index = build_genomesdb_index(genomesdb)

    # Build rows for genomes from the current run. Previous rows, if any, are
    # merged later and win/loss is resolved by accession deduplication.
    for rec in tqdm(accepted, desc="Building tables", unit="genome"):
        acc_raw = rec.annotations.get("accessions", [rec.id])[0]
        acc = canonical_accession(str(acc_raw))

        desc = rec.annotations.get("organism", rec.description or "")
        try:
            length = len(rec.seq)
            seq_str = str(rec.seq)
        except UndefinedSequenceError:
            continue
        pergc = gc_percent(seq_str)
        jumbo = jumbo_flag(length)
        molecule = get_molecule(rec)
        mod_date = get_modification_date(rec)
        division = get_division(rec)
        isolation_host = extract_isolation_host(rec)

        host = infer_host_from_species_and_tax(rec)
        lowest, genus, subfamily, family, order, cls, phylum, kingdom, realm, baltimore, class_scalar = parse_taxonomy(rec)

        total_cds, per_plus, per_minus, coding_capacity, coding_warning, trna_count = parse_prokka_metrics(genomesdb, acc, length)

        new_rows.append({
            "Accession": acc,
            "Description": desc,
            "Classification": class_scalar,
            "Genome Length (bp)": length,
            "Jumbophage": jumbo,
            "molGC (%)": pergc,
            "Molecule": molecule,
            "Modification Date": mod_date,
            "Number CDS": total_cds,
            "Positive Strand (%)": round(per_plus, 3),
            "Negative Strand (%)": round(per_minus, 3),
            "Coding Capacity (%)": round(coding_capacity, 3),
            "Low Coding Capacity Warning": coding_warning,
            "tRNAs": trna_count,
            "Host": host,
            "Lowest Taxa": lowest,
            "Genus": genus,
            "Sub-family": subfamily,
            "Family": family,
            "Order": order,
            "Class": cls,
            "Phylum": phylum,
            "Kingdom": kingdom,
            "Realm": realm,
            "Baltimore Group": baltimore,
            "Genbank Division": division,
            "Isolation Host (beware inconsistent and nonsense values)": isolation_host,
        })

    df = pd.DataFrame(new_rows)
    if previous_data is not None and not previous_data.empty:
        # Keep current-run rows on accession overlap so reruns replace stale
        # metadata instead of preserving older values.
        df = pd.concat([previous_data, df], ignore_index=True, sort=False)
        df = df.drop_duplicates(subset=["Accession"], keep="last")

        # Preserve legacy status flags from the previous table when the current
        # row does not populate them yet.
        previous_status = previous_data.drop_duplicates(subset=["Accession"], keep="last").set_index("Accession")
        for col in LEGACY_STATUS_COLUMNS:
            if col not in df.columns:
                df[col] = pd.NA
            if col not in previous_status.columns:
                continue
            current_text = df[col].fillna("").astype(str).str.strip()
            missing_mask = current_text.eq("") | current_text.str.lower().eq("nan")
            if missing_mask.any():
                df.loc[missing_mask, col] = df.loc[missing_mask, "Accession"].map(previous_status[col])

        eprint(f"[INFO] Included previous data TSV rows: {len(previous_data)}")

    if "Isolation Host (beware inconsistent and nonsense values)" in df.columns:
        df["Isolation Host (beware inconsistent and nonsense values)"] = (
            df["Isolation Host (beware inconsistent and nonsense values)"]
            .fillna("")
            .astype(str)
            .map(normalize_isolation_host)
        )

    for col in LEGACY_STATUS_COLUMNS:
        if col not in df.columns:
            df[col] = pd.NA

    if "Accession" not in df.columns:
        df = pd.DataFrame(columns=[
            "Accession", "Description", "Classification", "Genome Length (bp)", "Jumbophage", "molGC (%)",
            "Molecule", "Modification Date", "Number CDS", "Positive Strand (%)", "Negative Strand (%)",
            "Coding Capacity (%)", "Low Coding Capacity Warning", "tRNAs", "Host", "Lowest Taxa", "Genus",
            "Sub-family", "Family", "Order", "Class", "Phylum", "Kingdom", "Realm", "Baltimore Group",
            "Genbank Division", "Isolation Host (beware inconsistent and nonsense values)",
            "checkVrun", "taxmyphage run", "phatyp run", "phageleads run",
        ])

    metric_cols = [
        "Number CDS", "Positive Strand (%)", "Negative Strand (%)",
        "Coding Capacity (%)", "Low Coding Capacity Warning", "tRNAs",
    ]
    for col in metric_cols:
        if col not in df.columns:
            df[col] = pd.NA

    needs_metrics = df["Number CDS"].isna()
    if needs_metrics.any():
        for idx, row in df.loc[needs_metrics].iterrows():
            acc = canonical_accession(str(row.get("Accession", "")))
            try:
                genome_len = int(float(row.get("Genome Length (bp)", 0) or 0))
            except Exception:
                genome_len = 0
            total_cds, per_plus, per_minus, coding_capacity, coding_warning, trna_count = parse_prokka_metrics(genomesdb, acc, genome_len)
            df.at[idx, "Number CDS"] = total_cds
            df.at[idx, "Positive Strand (%)"] = round(per_plus, 3)
            df.at[idx, "Negative Strand (%)"] = round(per_minus, 3)
            df.at[idx, "Coding Capacity (%)"] = round(coding_capacity, 3)
            df.at[idx, "Low Coding Capacity Warning"] = coding_warning
            df.at[idx, "tRNAs"] = trna_count

    # Rebuild merged FASTAs from GenomesDB so the final outputs reflect the same
    # canonical per-accession FASTAs used by Prokka.
    merged_fasta_stats = write_merged_fastas(
        df=df,
        genomesdb=genomesdb,
        fasta_all=fasta_all,
        fasta_no_refseq=fasta_no_refseq,
        previous_genomes_fasta=previous_genomes_fasta,
    )
    eprint(f"[INFO] Wrote merged genome FASTA: {fasta_all}")
    eprint(f"[INFO] Wrote merged non-RefSeq FASTA: {fasta_no_refseq}")
    if merged_fasta_stats["recovered_from_previous"]:
        eprint(
            "[INFO] Recovered genome FASTAs from the previous release: "
            f"{merged_fasta_stats['recovered_from_previous']}"
        )

    with vcontact_map.open("w", encoding="utf-8") as map_out, \
            vcontact_proteins.open("w", encoding="utf-8") as prot_out, \
            website_table.open("w", encoding="utf-8") as html_out:
        map_out.write("protein_id,contig_id,keywords\n")
        html_out.write("Accession\tDescription\tGenome Length (KB)\tmolGC (%)\tGenus\tSub-family\tFamily\tHost\n")

        for row in df.to_dict("records"):
            acc = canonical_accession(str(row.get("Accession", "")))
            if not acc:
                continue

            desc = str(row.get("Description", ""))
            genus = str(row.get("Genus", "Unclassified"))
            subfamily = str(row.get("Sub-family", "Unclassified"))
            family = str(row.get("Family", "Unclassified"))
            lowest = str(row.get("Lowest Taxa", "Unclassified"))
            host = str(row.get("Host", "Unspecified"))

            try:
                length_bp = float(row.get("Genome Length (bp)", 0) or 0)
            except Exception:
                length_bp = 0.0
            try:
                gc_val = float(row.get("molGC (%)", 0) or 0)
            except Exception:
                gc_val = 0.0

            url = f'<a href="https://www.ncbi.nlm.nih.gov/nuccore/{acc}">{acc}</a>'
            html_len = int((length_bp / 1000.0) + 0.5)
            html_gc = int(gc_val + 0.5)
            html_out.write(f"{url}\t{desc}\t{html_len}\t{html_gc}\t{genus}\t{subfamily}\t{family}\t{host}\n")

            itol_items_genus.append((acc, genus))
            itol_items_sub.append((acc, subfamily))
            itol_items_family.append((acc, family))
            itol_items_lowest.append((acc, lowest))
            itol_items_host.append((acc, host))
            itol_items_node.append((acc, desc))
            itol_items_length.append((acc, round(length_bp / 1000.0, 3)))

            if not is_refseq(acc):
                genus_hex = "#D3D3D3" if genus in {"Unclassified", "Unspecified"} else deterministic_hex(genus)
                sub_hex = "#D3D3D3" if subfamily in {"Unclassified", "Unspecified"} else deterministic_hex(subfamily)
                fam_hex = "#D3D3D3" if family in {"Unclassified", "Unspecified"} else deterministic_hex(family)
                low_hex = "#D3D3D3" if lowest in {"Unclassified", "Unspecified"} else deterministic_hex(lowest)
                host_hex = "#D3D3D3" if host in {"Unclassified", "Unspecified"} else deterministic_hex(host)

                v_rows_genus.append((acc, desc, genus, genus_hex))
                v_rows_sub.append((acc, desc, subfamily, sub_hex))
                v_rows_family.append((acc, desc, family, fam_hex))
                v_rows_lowest.append((acc, desc, lowest, low_hex))
                v_rows_host.append((acc, desc, host, host_hex))

                faa = genomesdb_index.get(acc, {}).get("faa")
                if faa and faa.exists():
                    for prot in SeqIO.parse(str(faa), "fasta"):
                        map_out.write(f"{prot.id},{acc},none\n")
                        SeqIO.write(prot, prot_out, "fasta")

    df = reorder_legacy_status_columns(df)
    df.to_csv(tsv_main, sep="\t", index=False)

    df_no_refseq = df[~df["Accession"].astype(str).str.startswith("NC_")].copy()
    df_no_refseq = reorder_legacy_status_columns(df_no_refseq)
    df_no_refseq.to_csv(tsv_no_refseq, sep="\t", index=False)

    write_vcontact_annotation(vcontact_genus, "Node_ID\tDescription\tGenus\tColour (Genus)", v_rows_genus)
    write_vcontact_annotation(vcontact_sub, "Node_ID\tDescription\tSub-family\tColour (Sub-family)", v_rows_sub)
    write_vcontact_annotation(vcontact_family, "Node_ID\tDescription\tFamily\tColour (Family)", v_rows_family)
    write_vcontact_annotation(vcontact_lowest, "Node_ID\tDescription\tLowest Taxa\tColour (Lowest taxa)", v_rows_lowest)
    write_vcontact_annotation(vcontact_host, "Node_ID\tDescription\tHost\tColour (Host)", v_rows_host)

    write_itol_colorstrip(itol_genus, "Viral Genera", itol_items_genus)
    write_itol_colorstrip(itol_sub, "Viral Sub-family", itol_items_sub)
    write_itol_colorstrip(itol_family, "Viral Family", itol_items_family)
    write_itol_colorstrip(itol_lowest, "Lowest Viral Taxa", itol_items_lowest)
    write_itol_colorstrip(itol_host, "Bacterial Host", itol_items_host)
    write_itol_labels(itol_node, itol_items_node)
    write_itol_simplebar(itol_length, "Genome Length (KB)", itol_items_length)

    if make_mash:
        if not which("mash"):
            raise FileNotFoundError("mash not found in PATH. Install mash or omit --make-mash.")
        mash = which("mash") or "mash"
        eprint(f"[INFO] Creating MASH sketch: {mash_out}")
        run_cmd([mash, "sketch", "-i", "-s", "1000", str(fasta_all)], check=True, capture=False)

    return {
        "tsv_main": tsv_main,
        "tsv_no_refseq": tsv_no_refseq,
        "website_table": website_table,
        "vcontact_proteins": vcontact_proteins,
        "fasta_all": fasta_all,
        "fasta_no_refseq": fasta_no_refseq,
        "mash_out": mash_out,
        "missing_fasta_accessions": merged_fasta_stats["missing_fastas"],
    }


def prepare_checkv_input_fasta(
    *,
    current_accessions: List[str],
    previous_accessions: Optional[set[str]],
    genomesdb: Path,
    outdir: Path,
    date: str,
) -> Path:
    # For incremental runs, build a dedicated FASTA of accessions absent from
    # the previous data table so CheckV runs only on newly introduced genomes.
    if not previous_accessions:
        return outdir / f"{date}_genomes.fa"

    subset_path = outdir / f"{date}_genomes_new_to_previous_data_for_checkv.fa"
    selected = [
        canonical_accession(acc)
        for acc in current_accessions
        if canonical_accession(acc) not in previous_accessions
    ]
    subset_state = write_accession_fasta_subset(
        accessions=selected,
        genomesdb=genomesdb,
        output_fasta=subset_path,
    )
    if subset_state["missing_fastas"]:
        eprint(
            f"[WARNING] Accessions missing GenomesDB FASTA for CheckV input: "
            f"{len(subset_state['missing_fastas'])}"
        )
    return subset_path


def prepare_taxmyphage_input_fasta(
    *,
    current_accessions: List[str],
    previous_accessions: Optional[set[str]],
    genomesdb: Path,
    outdir: Path,
    date: str,
) -> Path:
    # TaxMyPhage follows the same automation rule as CheckV: all genomes for a
    # fresh run, or only accessions absent from the previous data table.
    if not previous_accessions:
        return outdir / f"{date}_genomes.fa"

    subset_path = outdir / f"{date}_genomes_new_to_previous_data_for_taxmyphage.fa"
    selected = [
        canonical_accession(acc)
        for acc in current_accessions
        if canonical_accession(acc) not in previous_accessions
    ]
    subset_state = write_accession_fasta_subset(
        accessions=selected,
        genomesdb=genomesdb,
        output_fasta=subset_path,
    )
    if subset_state["missing_fastas"]:
        eprint(
            f"[WARNING] Accessions missing GenomesDB FASTA for TaxMyPhage input: "
            f"{len(subset_state['missing_fastas'])}"
        )
    return subset_path


def main() -> int:
    """Run build-db, optional Prokka, export, and optional downstream annotation stages."""
    args = parse_args()
    ic = setup_debug(args.verbose)
    if ic:
        ic(args)

    date = today_stamp()
    outdir = Path(args.outdir) if args.outdir else Path(f"inphared_{date}")
    genomesdb = Path(args.genomesdb)
    previous_data_tsv = Path(args.previous_data_tsv).expanduser() if args.previous_data_tsv else None
    previous_genomes_fasta = Path(args.previous_genomes_fasta).expanduser() if args.previous_genomes_fasta else discover_previous_genomes_fasta(previous_data_tsv)

    ensure_dir(outdir)
    ensure_dir(genomesdb)

    if args.previous_genomes_fasta and (previous_genomes_fasta is None or not previous_genomes_fasta.exists()):
        eprint(f"[FATAL] --previous-genomes-fasta file not found: {args.previous_genomes_fasta}")
        return 2
    if previous_genomes_fasta:
        eprint(f"[INFO] Using previous genome FASTA fallback: {previous_genomes_fasta}")

    log_file = outdir / f"{date}.log"

    outputs_to_overwrite = [
        log_file,
    ]
    if args.force:
        for f in outputs_to_overwrite:
            if f.exists() or f.is_symlink():
                f.unlink()

    try:
        warn_missing_inclusion_accessions(Path(args.include) if args.include else None, previous_data_tsv)
    except ValueError as ex:
        eprint(f"[FATAL] Could not read --previous-data-tsv: {ex}")
        return 2
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2

    try:
        db_state = build_database_from_genbank(args=args, date=date, outdir=outdir, genomesdb=genomesdb, ic=ic)
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2
    except Exception as ex:
        eprint(f"[FATAL] Could not build database from GenBank: {ex}")
        return 2

    accepted = db_state["accepted"]

    # Run Prokka (optional) in parallel
    if not args.no_prokka:
        try:
            previous_accessions = (
                read_accessions_from_data_tsv(previous_data_tsv)
                if previous_data_tsv else None
            )
            run_prokka_stage(
                accepted_accessions=accepted_accessions_from_records(accepted),
                genomesdb=genomesdb,
                jobs=args.jobs,
                cpus=args.cpus,
                no_annotation=args.no_annotation,
                force=args.force,
                previous_accessions=previous_accessions,
                verbose=args.verbose,
                ic=ic,
            )
        except ValueError as ex:
            eprint(f"[FATAL] Could not read --previous-data-tsv: {ex}")
            return 2
        except FileNotFoundError as ex:
            eprint(f"[FATAL] {ex}")
            return 2

    else:
        eprint("[INFO] --no-prokka set: will not run Prokka. Will parse existing Prokka outputs if present.")

    try:
        previous_data = read_previous_data_frame(previous_data_tsv) if previous_data_tsv else None
        export_outputs_stage(
            accepted=accepted,
            date=date,
            outdir=outdir,
            genomesdb=genomesdb,
            make_mash=args.make_mash,
            force=args.force,
            previous_data=previous_data,
            previous_genomes_fasta=previous_genomes_fasta,
        )
    except ValueError as ex:
        eprint(f"[FATAL] Could not read --previous-data-tsv: {ex}")
        return 2
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2

    if args.run_checkv:
        try:
            previous_accessions = read_accessions_from_data_tsv(previous_data_tsv) if previous_data_tsv else None
            checkv_input = (
                Path(args.checkv_input_fasta).expanduser()
                if args.checkv_input_fasta else
                prepare_checkv_input_fasta(
                    current_accessions=accepted_accessions_from_records(accepted),
                    previous_accessions=previous_accessions,
                    genomesdb=genomesdb,
                    outdir=outdir,
                    date=date,
                )
            )
            run_checkv_stage(
                outdir=outdir,
                date=date,
                input_fasta=checkv_input,
                previous_data_present=previous_data_tsv is not None,
                checkv_bin=args.checkv_bin,
                database=args.checkv_database,
                threads=args.checkv_threads,
                remove_tmp=args.checkv_remove_tmp,
                force=args.force,
            )
        except ValueError as ex:
            eprint(f"[FATAL] Invalid CheckV configuration: {ex}")
            return 2
        except FileNotFoundError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except FileExistsError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except Exception as ex:
            eprint(f"[FATAL] Could not run CheckV stage: {ex}")
            return 2

    if args.run_taxmyphage:
        try:
            previous_accessions = read_accessions_from_data_tsv(previous_data_tsv) if previous_data_tsv else None
            taxmyphage_input = (
                Path(args.taxmyphage_input_fasta).expanduser()
                if args.taxmyphage_input_fasta else
                prepare_taxmyphage_input_fasta(
                    current_accessions=accepted_accessions_from_records(accepted),
                    previous_accessions=previous_accessions,
                    genomesdb=genomesdb,
                    outdir=outdir,
                    date=date,
                )
            )
            run_taxmyphage_and_merge_stage(
                outdir=outdir,
                date=date,
                input_fasta=taxmyphage_input,
                data_tsv=Path(args.taxmyphage_data_tsv).expanduser() if args.taxmyphage_data_tsv else None,
                taxmyphage_bin=args.taxmyphage_bin,
                threads=args.taxmyphage_threads,
                no_figures=not args.taxmyphage_figures,
                force=args.force,
            )
        except ValueError as ex:
            eprint(f"[FATAL] Invalid TaxMyPhage configuration: {ex}")
            return 2
        except FileNotFoundError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except FileExistsError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except Exception as ex:
            eprint(f"[FATAL] Could not run TaxMyPhage stage: {ex}")
            return 2

    eprint("[INFO] Finished. Outputs written to:")
    eprint(f"  outdir:    {outdir}")
    eprint(f"  GenomesDB: {genomesdb}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


def build_db_argparser() -> argparse.ArgumentParser:
    """Build the parser for the standalone stage-1 CLI."""
    p = argparse.ArgumentParser(description="Build INPHARED database assets from a GenBank input.")
    p.add_argument("--outdir", default=None, help="Output directory. Default: inphared_<DATE> (UTC).")
    p.add_argument("--genomesdb", default="GenomesDB", help="Directory for per-genome FASTA outputs.")
    p.add_argument("--gb", default=None, help="Path to existing GenBank (.gb/.gbk). Will be symlinked into outdir.")
    p.add_argument("--include", default="inclusion_list.txt", help="Inclusion list file (one accession per line). Default: inclusion_list.txt")
    p.add_argument("--exclude", default="exclusion_list.txt", help="Exclusion list file (one accession per line). Default: exclusion_list.txt")
    p.add_argument("--force", action="store_true", help="Overwrite database outputs for this run.")
    p.add_argument("--verbose", action="store_true", help="Verbose debugging (enables icecream if installed).")
    return p


def main_build_db() -> int:
    """Run only the stage-1 database build."""
    args = build_db_argparser().parse_args()
    ic = setup_debug(args.verbose)
    if ic:
        ic(args)

    date = today_stamp()
    outdir = Path(args.outdir) if args.outdir else Path(f"inphared_{date}")
    genomesdb = Path(args.genomesdb)

    ensure_dir(outdir)
    ensure_dir(genomesdb)

    # This CLI is intentionally thin: validate inputs, then hand off to the
    # shared stage implementation so root scripts and packaged entrypoints stay aligned.
    try:
        build_database_from_genbank(args=args, date=date, outdir=outdir, genomesdb=genomesdb, ic=ic)
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2
    except Exception as ex:
        eprint(f"[FATAL] Could not build database from GenBank: {ex}")
        return 2

    eprint("[INFO] Database build finished. Outputs written to:")
    eprint(f"  outdir:    {outdir}")
    eprint(f"  GenomesDB: {genomesdb}")
    return 0


def build_prokka_argparser() -> argparse.ArgumentParser:
    """Build the parser for the standalone Prokka-stage CLI."""
    p = argparse.ArgumentParser(description="Run Prokka on INPHARED GenomesDB FASTAs.")
    p.add_argument("--gb", default=None, help="Path to the GenBank (.gb/.gbk) used to build the database.")
    p.add_argument("--accepted-tsv", default=None, help="Path to the accepted accession TSV.")
    p.add_argument("--accepted-manifest", default=None, help="Path to the accepted manifest TSV from stage 1.")
    p.add_argument("--genomesdb", default="GenomesDB", help="Directory containing per-genome FASTA and Prokka outputs.")
    p.add_argument("--previous-data-tsv", default=None, help="Previous run *_data.tsv. If set, Prokka runs only for accessions not present in its Accession column.")
    p.add_argument("--cpus", type=int, default=4, help="Threads per Prokka run. Default 4.")
    p.add_argument("--jobs", type=int, default=1, help="Number of genomes to run Prokka on concurrently. Default 1.")
    p.add_argument("--no-annotation", action="store_true", help="Run Prokka with --noanno (gene calling only).")
    p.add_argument("--force", action="store_true", help="Overwrite existing Prokka outputs.")
    p.add_argument("--verbose", action="store_true", help="Verbose debugging (enables icecream if installed).")
    return p


def main_run_prokka() -> int:
    """Run only the Prokka stage using either the manifest or legacy accession TSV."""
    args = build_prokka_argparser().parse_args()
    ic = setup_debug(args.verbose)
    if ic:
        ic(args)

    gb_path = Path(args.gb).expanduser() if args.gb else None
    accepted_tsv = Path(args.accepted_tsv).expanduser() if args.accepted_tsv else None
    accepted_manifest = Path(args.accepted_manifest).expanduser() if args.accepted_manifest else None
    genomesdb = Path(args.genomesdb)
    previous_data_tsv = Path(args.previous_data_tsv).expanduser() if args.previous_data_tsv else None
    include_path = resolve_input_path(Path("inclusion_list.txt"))

    if not accepted_manifest and not accepted_tsv:
        eprint("[FATAL] Provide --accepted-manifest or --accepted-tsv")
        return 2
    if accepted_manifest and not accepted_manifest.exists():
        eprint(f"[FATAL] --accepted-manifest file not found: {accepted_manifest}")
        return 2
    if accepted_tsv and not accepted_tsv.exists():
        eprint(f"[FATAL] --accepted-tsv file not found: {accepted_tsv}")
        return 2
    if accepted_tsv and not gb_path:
        eprint("[FATAL] --gb is required when using --accepted-tsv")
        return 2
    if gb_path and not gb_path.exists():
        eprint(f"[FATAL] --gb file not found: {gb_path}")
        return 2
    if previous_data_tsv and not previous_data_tsv.exists():
        eprint(f"[FATAL] --previous-data-tsv file not found: {previous_data_tsv}")
        return 2
    ensure_dir(genomesdb)

    try:
        warn_missing_inclusion_accessions(include_path, previous_data_tsv)
    except ValueError as ex:
        eprint(f"[FATAL] Could not read --previous-data-tsv: {ex}")
        return 2
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2

    # Accept either the rich manifest or the older accepted-accessions TSV so
    # the Prokka stage can be rerun independently of stage 1 format changes.
    try:
        if accepted_manifest:
            accepted_accessions = read_accepted_manifest(accepted_manifest)["Accession"].astype(str).tolist()
        else:
            accepted_accessions = accepted_accessions_from_records(load_accepted_records_from_tsv(accepted_tsv, gb_path))
        previous_accessions = read_accessions_from_data_tsv(previous_data_tsv) if previous_data_tsv else None
        run_prokka_stage(
            accepted_accessions=accepted_accessions,
            genomesdb=genomesdb,
            jobs=args.jobs,
            cpus=args.cpus,
            no_annotation=args.no_annotation,
            force=args.force,
            previous_accessions=previous_accessions,
            verbose=args.verbose,
            ic=ic,
        )
    except ValueError as ex:
        eprint(f"[FATAL] Could not read --previous-data-tsv: {ex}")
        return 2
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2
    except Exception as ex:
        eprint(f"[FATAL] Could not run Prokka stage: {ex}")
        return 2

    eprint("[INFO] Prokka stage finished. Outputs written to:")
    eprint(f"  GenomesDB: {genomesdb}")
    return 0


def build_export_argparser() -> argparse.ArgumentParser:
    """Build the parser for the standalone export-stage CLI."""
    p = argparse.ArgumentParser(description="Export INPHARED tables and downstream annotation files.")
    p.add_argument("--gb", default=None, help="Path to the GenBank (.gb/.gbk) used to build the database.")
    p.add_argument("--accepted-tsv", default=None, help="Path to the accepted accession TSV.")
    p.add_argument("--accepted-manifest", default=None, help="Path to the accepted manifest TSV from stage 1.")
    p.add_argument("--genomesdb", default="GenomesDB", help="Directory containing per-genome FASTA and Prokka outputs.")
    p.add_argument("--previous-data-tsv", default=None, help="Previous run *_data.tsv to merge into final exported outputs.")
    p.add_argument("--previous-genomes-fasta", default=None, help="Previous run *_genomes.fa or *_genomes.fa.gz used to retain carried-forward sequences absent from GenomesDB. Default: detect beside --previous-data-tsv.")
    p.add_argument("--outdir", default=None, help="Output directory. Default: inphared_<DATE> (UTC).")
    p.add_argument("--date-stamp", default=None, help="Override date stamp used in output filenames.")
    p.add_argument("--make-mash", action="store_true", help="Create MASH sketch from filtered genomes.")
    p.add_argument("--run-checkv", action="store_true", help="Run CheckV after export and merge checkv_* columns into the data TSV.")
    p.add_argument("--checkv-input-fasta", default=None, help="Optional FASTA to send to CheckV. Default: outdir/<DATE>_genomes.fa if no previous data, otherwise outdir/<DATE>_genomes_new_to_previous_data_for_checkv.fa")
    p.add_argument("-d", "--checkv-database", default=DEFAULT_CHECKV_DATABASE, help=f"CheckV database path. Default: {DEFAULT_CHECKV_DATABASE}")
    p.add_argument("--checkv-threads", type=int, default=12, help="Threads to pass to CheckV. Default 12.")
    p.add_argument("--checkv-remove-tmp", action="store_true", help="Pass --remove_tmp to CheckV.")
    p.add_argument("--checkv-bin", default="checkv", help="Path to CheckV executable. Default: checkv")
    p.add_argument("--run-taxmyphage", action="store_true", help="Run TaxMyPhage after export and merge taxmyphage_* columns into the data TSV.")
    p.add_argument("--taxmyphage-input-fasta", default=None, help="Optional FASTA to send to TaxMyPhage. Default: outdir/<DATE>_genomes.fa if no previous data, otherwise outdir/<DATE>_genomes_new_to_previous_data_for_taxmyphage.fa")
    p.add_argument("--taxmyphage-data-tsv", default=None, help="Optional extra data TSV to also merge TaxMyPhage results into. The export run still updates outdir/<DATE>_data.tsv.")
    p.add_argument("--taxmyphage-bin", default="taxmyphage", help="Path to TaxMyPhage executable. Default: taxmyphage")
    p.add_argument("--taxmyphage-threads", type=int, default=12, help="Threads to pass to TaxMyPhage. Default 12.")
    p.add_argument("--taxmyphage-figures", action="store_true", help="Allow TaxMyPhage to generate figures. Default is off.")
    p.add_argument("--force", action="store_true", help="Overwrite export outputs for this run.")
    return p


def main_export_outputs() -> int:
    """Run only the export stage and optional post-export annotation steps."""
    args = build_export_argparser().parse_args()

    gb_path = Path(args.gb).expanduser() if args.gb else None
    accepted_tsv = Path(args.accepted_tsv).expanduser() if args.accepted_tsv else None
    accepted_manifest = Path(args.accepted_manifest).expanduser() if args.accepted_manifest else None
    genomesdb = Path(args.genomesdb)
    previous_data_tsv = Path(args.previous_data_tsv).expanduser() if args.previous_data_tsv else None
    previous_genomes_fasta = Path(args.previous_genomes_fasta).expanduser() if args.previous_genomes_fasta else discover_previous_genomes_fasta(previous_data_tsv)
    include_path = resolve_input_path(Path("inclusion_list.txt"))
    date = args.date_stamp or today_stamp()
    outdir = Path(args.outdir) if args.outdir else Path(f"inphared_{date}")

    if not accepted_manifest and not accepted_tsv:
        eprint("[FATAL] Provide --accepted-manifest or --accepted-tsv")
        return 2
    if accepted_manifest and not accepted_manifest.exists():
        eprint(f"[FATAL] --accepted-manifest file not found: {accepted_manifest}")
        return 2
    if accepted_tsv and not accepted_tsv.exists():
        eprint(f"[FATAL] --accepted-tsv file not found: {accepted_tsv}")
        return 2
    if accepted_tsv and not gb_path:
        eprint("[FATAL] --gb is required when using --accepted-tsv")
        return 2
    if gb_path and not gb_path.exists():
        eprint(f"[FATAL] --gb file not found: {gb_path}")
        return 2
    if previous_data_tsv and not previous_data_tsv.exists():
        eprint(f"[FATAL] --previous-data-tsv file not found: {previous_data_tsv}")
        return 2
    if args.previous_genomes_fasta and (previous_genomes_fasta is None or not previous_genomes_fasta.exists()):
        eprint(f"[FATAL] --previous-genomes-fasta file not found: {args.previous_genomes_fasta}")
        return 2
    if previous_genomes_fasta:
        eprint(f"[INFO] Using previous genome FASTA fallback: {previous_genomes_fasta}")
    ensure_dir(outdir)
    ensure_dir(genomesdb)

    try:
        warn_missing_inclusion_accessions(include_path, previous_data_tsv)
    except ValueError as ex:
        eprint(f"[FATAL] Could not read previous data TSV: {ex}")
        return 2
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2

    # Export can run from either the stage-1 manifest or the older
    # accepted-accession TSV + GenBank pair.
    try:
        if accepted_manifest:
            accepted_df = read_accepted_manifest(accepted_manifest)
            accepted = []
            current_accessions = accepted_df["Accession"].astype(str).tolist()
            # The manifest already contains stage-1 metadata, so treat it as
            # previous rows to merge with any older full data TSV.
            manifest_previous = accepted_df.drop(columns=["Is RefSeq", "Per FASTA Path", "Prokka Dir", "Prokka FAA Path", "Prokka GBK Path", "Prokka GBF Path"], errors="ignore")
        else:
            accepted = load_accepted_records_from_tsv(accepted_tsv, gb_path)
            current_accessions = accepted_accessions_from_records(accepted)
            manifest_previous = None
        previous_data = read_previous_data_frame(previous_data_tsv) if previous_data_tsv else None
        if manifest_previous is not None and not manifest_previous.empty:
            if previous_data is not None and not previous_data.empty:
                previous_status = previous_data.drop_duplicates(subset=["Accession"], keep="last").set_index("Accession")
                for col in LEGACY_STATUS_COLUMNS:
                    if col not in manifest_previous.columns:
                        manifest_previous[col] = pd.NA
                    if col not in previous_status.columns:
                        continue
                    current_text = manifest_previous[col].fillna("").astype(str).str.strip()
                    missing_mask = current_text.eq("") | current_text.str.lower().eq("nan")
                    if missing_mask.any():
                        manifest_previous.loc[missing_mask, col] = (
                            manifest_previous.loc[missing_mask, "Accession"].map(previous_status[col])
                        )
            previous_data = pd.concat([previous_data, manifest_previous], ignore_index=True, sort=False) if previous_data is not None and not previous_data.empty else manifest_previous
        export_outputs_stage(
            accepted=accepted,
            date=date,
            outdir=outdir,
            genomesdb=genomesdb,
            make_mash=args.make_mash,
            force=args.force,
            previous_data=previous_data,
            previous_genomes_fasta=previous_genomes_fasta,
        )
    except ValueError as ex:
        eprint(f"[FATAL] Could not read previous data TSV: {ex}")
        return 2
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2
    except Exception as ex:
        eprint(f"[FATAL] Could not export outputs: {ex}")
        return 2

    if args.run_checkv:
        try:
            previous_accessions = read_accessions_from_data_tsv(previous_data_tsv) if previous_data_tsv else None
            checkv_input = (
                Path(args.checkv_input_fasta).expanduser()
                if args.checkv_input_fasta else
                prepare_checkv_input_fasta(
                    current_accessions=current_accessions,
                    previous_accessions=previous_accessions,
                    genomesdb=genomesdb,
                    outdir=outdir,
                    date=date,
                )
            )
            run_checkv_stage(
                outdir=outdir,
                date=date,
                input_fasta=checkv_input,
                previous_data_present=previous_data_tsv is not None,
                checkv_bin=args.checkv_bin,
                database=args.checkv_database,
                threads=args.checkv_threads,
                remove_tmp=args.checkv_remove_tmp,
                force=args.force,
            )
        except ValueError as ex:
            eprint(f"[FATAL] Invalid CheckV configuration: {ex}")
            return 2
        except FileNotFoundError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except FileExistsError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except Exception as ex:
            eprint(f"[FATAL] Could not run CheckV stage: {ex}")
            return 2

    if args.run_taxmyphage:
        try:
            previous_accessions = read_accessions_from_data_tsv(previous_data_tsv) if previous_data_tsv else None
            taxmyphage_input = (
                Path(args.taxmyphage_input_fasta).expanduser()
                if args.taxmyphage_input_fasta else
                prepare_taxmyphage_input_fasta(
                    current_accessions=current_accessions,
                    previous_accessions=previous_accessions,
                    genomesdb=genomesdb,
                    outdir=outdir,
                    date=date,
                )
            )
            run_taxmyphage_and_merge_stage(
                outdir=outdir,
                date=date,
                input_fasta=taxmyphage_input,
                data_tsv=Path(args.taxmyphage_data_tsv).expanduser() if args.taxmyphage_data_tsv else None,
                taxmyphage_bin=args.taxmyphage_bin,
                threads=args.taxmyphage_threads,
                no_figures=not args.taxmyphage_figures,
                force=args.force,
            )
        except ValueError as ex:
            eprint(f"[FATAL] Invalid TaxMyPhage configuration: {ex}")
            return 2
        except FileNotFoundError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except FileExistsError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except Exception as ex:
            eprint(f"[FATAL] Could not run TaxMyPhage stage: {ex}")
            return 2

    eprint("[INFO] Export stage finished. Outputs written to:")
    eprint(f"  outdir:    {outdir}")
    eprint(f"  GenomesDB: {genomesdb}")
    return 0


def build_downstream_argparser(tool_name: str) -> argparse.ArgumentParser:
    """Build a merge-only parser for a downstream annotation tool."""
    parser = argparse.ArgumentParser(
        description=f"Run {tool_name} and merge its results into existing INPHARED export TSVs without rebuilding the export."
    )
    parser.add_argument("--accepted-manifest", required=True, help="Current run accepted manifest TSV.")
    parser.add_argument("--previous-data-tsv", default=None, help="Previous release data TSV; used to select only new accessions.")
    missing_annotation_columns = {
        "CheckV": "checkVrun",
        "PhaBOX PhaTYP": "phatyp_lifestyle",
        "PhageLeads": "phageleads_lifestyle",
    }
    input_help = (
        f"Optional explicit FASTA. Default: build a FASTA only for rows with blank {missing_annotation_columns[tool_name]}."
        if tool_name in missing_annotation_columns
        else "Optional explicit FASTA. Default: build a FASTA of accessions new relative to --previous-data-tsv."
    )
    parser.add_argument("--input-fasta", default=None, help=input_help)
    parser.add_argument("--genomesdb", default="GenomesDB", help="Directory containing per-accession FASTAs.")
    parser.add_argument("--outdir", required=True, help="Existing export output directory whose TSVs will be updated.")
    parser.add_argument("--date-stamp", required=True, help="Date stamp of the existing export, e.g. 25Jul2026.")
    parser.add_argument("--force", action="store_true", help="Replace an existing downstream-tool output directory before rerunning.")
    return parser


def prepare_merge_only_input(args: argparse.Namespace, *, tool_name: str) -> Tuple[Path, Path, str, Optional[set[str]], List[str]]:
    """Validate common downstream arguments and select the annotation FASTA."""
    manifest = Path(args.accepted_manifest).expanduser()
    outdir = Path(args.outdir).expanduser()
    genomesdb = Path(args.genomesdb).expanduser()
    date = args.date_stamp
    previous_data_tsv = Path(args.previous_data_tsv).expanduser() if args.previous_data_tsv else None

    if not manifest.exists():
        raise FileNotFoundError(f"--accepted-manifest file not found: {manifest}")
    if previous_data_tsv and not previous_data_tsv.exists():
        raise FileNotFoundError(f"--previous-data-tsv file not found: {previous_data_tsv}")
    if not genomesdb.exists():
        raise FileNotFoundError(f"--genomesdb directory not found: {genomesdb}")
    if not (outdir / f"{date}_data.tsv").exists():
        raise FileNotFoundError(f"Existing export data TSV not found: {outdir / f'{date}_data.tsv'}")

    current_accessions = read_accepted_manifest(manifest)["Accession"].astype(str).tolist()
    previous_accessions = read_accessions_from_data_tsv(previous_data_tsv) if previous_data_tsv else None
    if args.input_fasta:
        input_fasta = Path(args.input_fasta).expanduser()
        if not input_fasta.exists():
            raise FileNotFoundError(f"--input-fasta file not found: {input_fasta}")
        return input_fasta, outdir, date, previous_accessions, current_accessions

    if tool_name in {"CheckV", "PhaTYP", "PhageLeads"}:
        # These tools choose their input from missing annotation values in the
        # current exported table, not from a previous-release accession list.
        suffix = {
            "CheckV": "checkv",
            "PhaTYP": "phatyp",
            "PhageLeads": "phageleads",
        }[tool_name]
        result_column = {
            "CheckV": "checkVrun",
            "PhaTYP": "phatyp_lifestyle",
            "PhageLeads": "phageleads_lifestyle",
        }[tool_name]
        return (
            prepare_missing_annotation_input_fasta(
                data_tsv=outdir / f"{date}_data.tsv",
                genomesdb=genomesdb,
                outdir=outdir,
                date=date,
                result_column=result_column,
                output_suffix=suffix,
                tool_name=tool_name,
                force=args.force,
            ),
            outdir,
            date,
            previous_accessions,
            current_accessions,
        )
    input_fasta = prepare_taxmyphage_input_fasta(
        current_accessions=current_accessions,
        previous_accessions=previous_accessions,
        genomesdb=genomesdb,
        outdir=outdir,
        date=date,
    )
    return input_fasta, outdir, date, previous_accessions, current_accessions


def main_run_checkv() -> int:
    """Run and merge CheckV without rebuilding existing export outputs."""
    parser = build_downstream_argparser("CheckV")
    parser.add_argument("-d", "--checkv-database", default=DEFAULT_CHECKV_DATABASE, help=f"CheckV database path. Default: {DEFAULT_CHECKV_DATABASE}")
    parser.add_argument("--checkv-threads", type=int, default=12, help="Threads to pass to CheckV. Default: 12.")
    parser.add_argument("--checkv-remove-tmp", action="store_true", help="Pass --remove_tmp to CheckV.")
    parser.add_argument("--checkv-bin", default="checkv", help="Path to CheckV executable. Default: checkv.")
    args = parser.parse_args()
    try:
        input_fasta, outdir, date, previous_accessions, _ = prepare_merge_only_input(args, tool_name="CheckV")
        run_checkv_stage(
            outdir=outdir,
            date=date,
            input_fasta=input_fasta,
            previous_data_present=previous_accessions is not None,
            checkv_bin=args.checkv_bin,
            database=args.checkv_database,
            threads=args.checkv_threads,
            remove_tmp=args.checkv_remove_tmp,
            force=args.force,
        )
    except (FileNotFoundError, FileExistsError, ValueError, RuntimeError) as exc:
        eprint(f"[FATAL] Could not run merge-only CheckV: {exc}")
        return 2
    return 0


def main_run_taxmyphage() -> int:
    """Run and merge TaxMyPhage without rebuilding existing export outputs."""
    parser = build_downstream_argparser("TaxMyPhage")
    parser.add_argument("--taxmyphage-bin", default="taxmyphage", help="Path to TaxMyPhage executable. Default: taxmyphage.")
    parser.add_argument("--taxmyphage-threads", type=int, default=12, help="Threads to pass to TaxMyPhage. Default: 12.")
    parser.add_argument("--taxmyphage-figures", action="store_true", help="Allow TaxMyPhage to generate figures.")
    args = parser.parse_args()
    try:
        input_fasta, outdir, date, _, _ = prepare_merge_only_input(args, tool_name="TaxMyPhage")
        run_taxmyphage_and_merge_stage(
            outdir=outdir,
            date=date,
            input_fasta=input_fasta,
            data_tsv=None,
            taxmyphage_bin=args.taxmyphage_bin,
            threads=args.taxmyphage_threads,
            no_figures=not args.taxmyphage_figures,
            force=args.force,
        )
    except (FileNotFoundError, FileExistsError, ValueError, RuntimeError) as exc:
        eprint(f"[FATAL] Could not run merge-only TaxMyPhage: {exc}")
        return 2
    return 0


def main_run_phatyp() -> int:
    """Run and merge PhaBOX PhaTYP without rebuilding existing export outputs."""
    parser = build_downstream_argparser("PhaBOX PhaTYP")
    parser.add_argument(
        "--phabox-bin",
        default="phabox2",
        help="Path to the PhaBOX phabox2 executable. Default: phabox2.",
    )
    parser.add_argument(
        "--phabox-database",
        default=DEFAULT_PHABOX_DATABASE,
        help=f"PhaBOX database directory. Default: {DEFAULT_PHABOX_DATABASE}",
    )
    parser.add_argument("--phatyp-threads", type=int, default=12, help="Threads to pass to PhaTYP. Default: 12.")
    args = parser.parse_args()
    try:
        _, outdir, date, _, _ = prepare_merge_only_input(args, tool_name="PhaTYP")
        primary_data_tsv = outdir / f"{date}_data.tsv"
        input_fasta = (
            Path(args.input_fasta).expanduser()
            if args.input_fasta else
            prepare_phatyp_input_fasta(
                data_tsv=primary_data_tsv,
                genomesdb=Path(args.genomesdb).expanduser(),
                outdir=outdir,
                date=date,
                force=args.force,
            )
        )
        run_phatyp_and_merge_stage(
            outdir=outdir,
            date=date,
            input_fasta=input_fasta,
            phabox_bin=args.phabox_bin,
            database=args.phabox_database,
            threads=args.phatyp_threads,
            force=args.force,
        )
    except (FileNotFoundError, FileExistsError, ValueError, RuntimeError) as exc:
        eprint(f"[FATAL] Could not run merge-only PhaTYP: {exc}")
        return 2
    return 0


def main_run_phageleads() -> int:
    """Run and merge parallel PhageLeads summaries without rebuilding exports."""
    parser = build_downstream_argparser("PhageLeads")
    parser.add_argument(
        "--phageleads-script",
        default=DEFAULT_PHAGELEADS_SCRIPT,
        help=f"Path to phageleads_parallel.py. Default: {DEFAULT_PHAGELEADS_SCRIPT}",
    )
    parser.add_argument("--phageleads-python", default="python3", help="Python executable for PhageLeads. Default: python3.")
    parser.add_argument("--phageleads-jobs", type=int, default=8, help="Parallel PhageLeads worker processes. Default: 8.")
    parser.add_argument(
        "--phageleads-include-abricate",
        action="store_true",
        help="Run optional Abricate AMR/virulence searches. Default is lifestyle-only mode.",
    )
    args = parser.parse_args()
    try:
        _, outdir, date, _, _ = prepare_merge_only_input(args, tool_name="PhageLeads")
        primary_data_tsv = outdir / f"{date}_data.tsv"
        input_fasta = (
            Path(args.input_fasta).expanduser()
            if args.input_fasta else
            prepare_missing_annotation_input_fasta(
                data_tsv=primary_data_tsv,
                genomesdb=Path(args.genomesdb).expanduser(),
                outdir=outdir,
                date=date,
                result_column="phageleads_lifestyle",
                output_suffix="phageleads",
                tool_name="PhageLeads",
                force=args.force,
            )
        )
        run_phageleads_and_merge_stage(
            outdir=outdir,
            date=date,
            input_fasta=input_fasta,
            phageleads_script=args.phageleads_script,
            python_bin=args.phageleads_python,
            jobs=args.phageleads_jobs,
            include_abricate=args.phageleads_include_abricate,
            force=args.force,
        )
    except (FileNotFoundError, FileExistsError, ValueError, RuntimeError) as exc:
        eprint(f"[FATAL] Could not run merge-only PhageLeads: {exc}")
        return 2
    return 0


def build_prior_annotation_merge_argparser(tool_name: str) -> argparse.ArgumentParser:
    """Build a parser for copying one tool's prior annotations into an export."""
    parser = argparse.ArgumentParser(
        description=f"Merge prior {tool_name} columns into existing clean INPHARED export TSVs."
    )
    parser.add_argument("--previous-data-tsv", required=True, help="Older INPHARED data TSV containing annotations to carry forward.")
    parser.add_argument("--outdir", required=True, help="Existing clean export output directory to update.")
    parser.add_argument("--date-stamp", required=True, help="Date stamp of the clean export, e.g. 10Aug2026.")
    parser.add_argument("--overwrite", action="store_true", help="Replace populated current annotation values. Default fills blanks only.")
    return parser


def main_merge_prior_annotation(tool_name: str) -> int:
    """Merge prior CheckV or TaxMyPhage columns into both export TSV variants."""
    parser = build_prior_annotation_merge_argparser(tool_name)
    args = parser.parse_args()
    previous_data_tsv = Path(args.previous_data_tsv).expanduser()
    outdir = Path(args.outdir).expanduser()
    targets = [outdir / f"{args.date_stamp}_data.tsv", outdir / f"{args.date_stamp}_data_excluding_refseq.tsv"]
    merge_function = (
        merge_prior_checkv_data_into_tsv
        if tool_name == "CheckV"
        else merge_prior_taxmyphage_data_into_tsv
    )
    try:
        if not previous_data_tsv.is_file():
            raise FileNotFoundError(f"--previous-data-tsv file not found: {previous_data_tsv}")
        if not targets[0].is_file():
            raise FileNotFoundError(f"Current export data TSV not found: {targets[0]}")
        states = []
        for target in targets:
            if target.is_file():
                states.append(
                    merge_function(
                        data_tsv=target,
                        previous_data_tsv=previous_data_tsv,
                        overwrite=args.overwrite,
                    )
                )
        eprint(
            f"[INFO] Merged prior {tool_name} annotations for accessions: "
            f"{len(states[0]['merged_accessions']) if states else 0}"
        )
    except (FileNotFoundError, ValueError) as exc:
        eprint(f"[FATAL] Could not merge prior {tool_name} data: {exc}")
        return 2
    return 0


def main_merge_prior_checkv() -> int:
    """CLI entrypoint for carrying prior CheckV columns into a clean export."""
    return main_merge_prior_annotation("CheckV")


def main_merge_prior_taxmyphage() -> int:
    """CLI entrypoint for carrying prior TaxMyPhage columns into a clean export."""
    return main_merge_prior_annotation("TaxMyPhage")


def build_argparser() -> argparse.ArgumentParser:
    """Build the older combined parser retained for compatibility."""
    p = argparse.ArgumentParser(description="INPHARED Python rewrite (Pandas + parallel Prokka).")
    p.add_argument("--outdir", default=None, help="Output directory. Default: inphared_<DATE> (UTC).")
    p.add_argument("--genomesdb", default="GenomesDB", help="Directory for per-genome FASTA/Prokka outputs")
    p.add_argument("--gb", default=None, help="Path to existing GenBank (.gb/.gbk). Will be symlinked into outdir.")
    p.add_argument("--include", default="inclusion_list.txt", help="Inclusion list file (one accession per line). Default: inclusion_list.txt")
    p.add_argument("--exclude", default="exclusion_list.txt", help="Exclusion list file (one accession per line). Default: exclusion_list.txt")
    p.add_argument("--cpus", type=int, default=8, help="Threads per Prokka run. Default 8.")
    p.add_argument("--jobs", type=int, default=4, help="Number of genomes to run Prokka on concurrently. Default 4.")
    p.add_argument("--no-prokka", action="store_true", help="Do not run Prokka.")
    p.add_argument("--no-annotation", action="store_true", help="Run Prokka with --noanno (gene calling only).")
    p.add_argument("--make-mash", action="store_true", help="Create MASH sketch from filtered genomes.")
    p.add_argument("--force", action="store_true", help="Overwrite outputs for this run.")
    p.add_argument("--verbose", action="store_true", help="Verbose debugging (enables icecream if installed).")
    return p
