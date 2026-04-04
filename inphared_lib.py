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
    print(*args, file=sys.stderr, **kwargs)


def run_cmd(cmd: List[str], *, check: bool = True, capture: bool = False) -> subprocess.CompletedProcess:
    """Run a command safely (no shell)."""
    if capture:
        return subprocess.run(cmd, check=check, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return subprocess.run(cmd, check=check)


def which(tool: str) -> Optional[str]:
    return shutil.which(tool)


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def resolve_input_path(path: Optional[Path]) -> Optional[Path]:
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
    if not path:
        return set()
    df = pd.read_csv(path, sep="\t", usecols=["Accession"], dtype={"Accession": str}, low_memory=False)
    return {canonical_accession(str(x)) for x in df["Accession"].dropna().astype(str)}


def read_previous_data_frame(path: Optional[Path]) -> pd.DataFrame:
    if not path:
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t", dtype={"Accession": str}, low_memory=False)
    if "Accession" not in df.columns:
        raise ValueError("Previous data TSV must contain an Accession column")
    df["Accession"] = df["Accession"].astype(str).map(canonical_accession)
    return df


def warn_missing_inclusion_accessions(include_path: Optional[Path], previous_data_tsv: Optional[Path]) -> List[str]:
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


def build_genomesdb_index(genomesdb: Path) -> Dict[str, Dict[str, Path]]:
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
    return [canonical_accession(str(r.annotations.get("accessions", [r.id])[0])) for r in records]


def build_manifest_rows(records: List[SeqRecord], genomesdb: Path) -> List[Dict[str, object]]:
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

ISOLATION_HOST_CANONICAL = {
    "mycobacterium smegmatis str. mc2 155": "Mycobacterium smegmatis str. MC2 155",
    "synechococcus sp. wh7803": "Synechococcus sp. WH7803",
    "escherichia coli k-12 subsr. mg1655": "Escherichia coli K-12 subsr. MG1655",
    "propionibacterium acnes atcc 6919": "Propionibacterium acnes ATCC 6919",
    "microbacterium foliorum nrrl b-24224 sea": "Microbacterium foliorum NRRL B-24224 SEA",
}


def passes_filter(record: SeqRecord, exclusion: set[str]) -> bool:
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
    return "TRUE" if length_bp >= 200000 else "FALSE"


def gc_percent(seq: str) -> float:
    if not seq:
        return 0.0
    gc = sum(1 for c in seq if c in "gGcC")
    return round((gc / len(seq)) * 100.0, 3)


def get_modification_date(record: SeqRecord) -> str:
    d = record.annotations.get("date") or record.annotations.get("dates")
    if isinstance(d, list) and d:
        return str(d[0])
    if isinstance(d, str):
        return d
    return "NA"


def get_molecule(record: SeqRecord) -> str:
    return record.annotations.get("molecule_type", record.annotations.get("molecule", "NA"))


def get_division(record: SeqRecord) -> str:
    return record.annotations.get("data_file_division", record.annotations.get("division", "NA"))


def extract_isolation_host(record: SeqRecord) -> str:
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

    # If outputs exist, skip unless --force
    gff = prokka_dir / f"{acc}.gff"
    gbk = prokka_dir / f"{acc}.gbk"
    gbf = prokka_dir / f"{acc}.gbf"
    if (not force) and (prokka_dir.exists() or gff.exists() or gbk.exists() or gbf.exists()):
        return acc, 0, "SKIP_EXISTS"

    # Input FASTA must exist
    contigs_fa = genomesdb / f"{acc}.fasta"
    if not contigs_fa.exists():
        return acc, 2, f"FAILED: missing input FASTA: {contigs_fa}"

    # If forcing, remove existing Prokka directory entirely
    if force and prokka_dir.exists():
        shutil.rmtree(prokka_dir)

    # ⚠️ DO NOT create prokka_dir here — Prokka must do it itself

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
    for i in range(0, len(iterable), n):
        yield iterable[i:i + n]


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
    Download GenBank records using EDirect (shell pipeline).
    Uses chunked accession OR-queries to reduce query length issues.
    """
    tmp = out_gb.with_suffix(".tmp.gb")
    if tmp.exists():
        tmp.unlink()

    def fetch_query(query: str, append: bool) -> None:
        slen = f"{min_len}:{max_len} [SLEN]"
        cmd = f'{esearch} -db nucleotide -query "{query}" | {efilter} -query "{slen}" | {efetch} -format gb'
        mode = "ab" if append else "wb"
        with open(tmp, mode) as fh:
            p = subprocess.run(cmd, shell=True, stdout=fh, stderr=subprocess.PIPE, text=True)
            if p.returncode != 0:
                raise RuntimeError(f"EDirect pipeline failed: {p.stderr}")

    first = True
    if include_accs:
        for block in chunked(include_accs, 200):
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
    with path.open("w", encoding="utf-8") as out:
        out.write("# Node labels\n\nLABELS\n\nSEPARATOR TAB\n\nDATA\n\n")
        for node_id, desc in items:
            out.write(f"{node_id}\t{desc} ({node_id})\n")


def write_itol_simplebar(path: Path, label: str, items: List[Tuple[str, float]]) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write("# Simple bar\n\nDATASET_SIMPLEBAR\n\nSEPARATOR TAB\n\n")
        out.write(f"DATASET_LABEL\t{label}\n\n")
        out.write("COLOR\t#3186f5\n\nWIDTH\t100\n\nDATA\n\n")
        for node_id, value in items:
            out.write(f"{node_id}\t{value}\n")


def write_vcontact_annotation(path: Path, header: str, rows: List[Tuple[str, str, str, str]]) -> None:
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
CHECKV_MERGE_EXCLUDE_COLUMNS = {"contig_id", "contig_length"}
LEGACY_STATUS_COLUMNS = ["checkVrun", "taxmyphage run"]


def normalize_taxmyphage_value(value: object) -> str:
    text = str(value or "").strip()
    if not text or text.lower() in {"nan", "none"}:
        return "Unclassified"
    if text == "Not Defined Yet":
        return "Unclassified"
    return text


def reorder_legacy_status_columns(df: pd.DataFrame) -> pd.DataFrame:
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
    if shutil.which(taxmyphage_bin) is None:
        raise FileNotFoundError(f"TaxMyPhage executable not found in PATH or not executable: {taxmyphage_bin}")

    outdir = outdir.resolve()
    input_fasta = (input_fasta or (outdir / f"{date}_genomes_new_to_genomesdb.fa")).resolve()
    data_tsv = (data_tsv or (outdir / f"{date}_data.tsv")).resolve()
    summary_dir = outdir / "taxmyphage_results"
    summary_tsv = summary_dir / "Summary_taxonomy.tsv"

    if not input_fasta.exists():
        raise FileNotFoundError(f"TaxMyPhage input FASTA not found: {input_fasta}")
    if not data_tsv.exists():
        raise FileNotFoundError(f"INPHARED data TSV not found for TaxMyPhage merge: {data_tsv}")
    if threads < 1:
        raise ValueError("TaxMyPhage threads must be at least 1")

    query_count = sum(1 for _ in SeqIO.parse(str(input_fasta), "fasta"))
    if query_count == 0:
        eprint(f"[INFO] TaxMyPhage input FASTA is empty, skipping run and merge: {input_fasta}")
        return {"input_fasta": input_fasta, "data_tsv": data_tsv, "summary_tsv": summary_tsv, "merged_accessions": []}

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

    merge_state = merge_taxmyphage_summary_into_tsv(data_tsv=data_tsv, summary_tsv=summary_tsv)

    data_no_refseq = outdir / f"{date}_data_excluding_refseq.tsv"
    if data_no_refseq.exists():
        merge_taxmyphage_summary_into_tsv(data_tsv=data_no_refseq, summary_tsv=summary_tsv)

    eprint(f"[INFO] TaxMyPhage merged into data TSV for accessions: {len(merge_state['merged_accessions'])}")
    return {
        "input_fasta": input_fasta,
        "data_tsv": data_tsv,
        "summary_tsv": summary_tsv,
        "merged_accessions": merge_state["merged_accessions"],
    }


def run_checkv_stage(
    *,
    outdir: Path,
    date: str,
    input_fasta: Optional[Path],
    checkv_bin: str,
    database: Optional[str],
    threads: int,
    remove_tmp: bool,
    force: bool,
) -> Dict[str, object]:
    if shutil.which(checkv_bin) is None:
        raise FileNotFoundError(f"CheckV executable not found in PATH or not executable: {checkv_bin}")

    outdir = outdir.resolve()
    input_fasta = (input_fasta or (outdir / f"{date}_genomes_new_to_genomesdb.fa")).resolve()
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

    for acc in shared:
        row = summary.loc[acc]
        for col in merge_columns:
            df.loc[df["Accession"] == acc, f"checkv_{col}"] = row.get(col, pd.NA)
        df.loc[df["Accession"] == acc, "checkVrun"] = "1"

    df = reorder_legacy_status_columns(df)
    out_path = out_tsv or data_tsv
    df.to_csv(out_path, sep="\t", index=False)
    return {"out_tsv": out_path, "merged_accessions": shared, "merged_columns": [f"checkv_{c}" for c in merge_columns]}


# ----------------------------
# CLI / main pipeline
# ----------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="INPHARED Generation).")
    p.add_argument("--outdir", default=None, help="Output directory. Default: inphared_<DATE> (UTC).")
    p.add_argument("--genomesdb", default="GenomesDB", help="Directory for per-genome FASTA/Prokka outputs.")
    p.add_argument("--gb", default=None, help="Path to existing GenBank (.gb/.gbk). Will be symlinked into outdir.")
    p.add_argument("--include", default="inclusion_list.txt", help="Inclusion list file (one accession per line). Default: inclusion_list.txt")
    p.add_argument("--exclude", default="exclusion_list.txt", help="Exclusion list file (one accession per line). Default: exclusion_list.txt")
    p.add_argument("--previous-data-tsv", default=None, help="Previous run *_data.tsv. If set, Prokka runs only for accessions not present in its Accession column.")
    p.add_argument("--cpus", type=int, default=4, help="Threads per Prokka run. Default 4.")
    p.add_argument("--jobs", type=int, default=1, help="Number of genomes to run Prokka on concurrently. Default 1.")
    p.add_argument("--no-prokka", action="store_true", help="Do not run Prokka (tables use existing outputs if present).")
    p.add_argument("--no-annotation", action="store_true", help="Run Prokka with --noanno (gene calling only).")
    p.add_argument("--make-mash", action="store_true", help="Create MASH sketch from filtered genomes.")
    p.add_argument("--run-taxmyphage", action="store_true", help="Run TaxMyPhage after export and merge taxmyphage_* columns into the data TSV.")
    p.add_argument("--taxmyphage-input-fasta", default=None, help="Optional FASTA to send to TaxMyPhage. Default: outdir/<DATE>_genomes_new_to_genomesdb.fa")
    p.add_argument("--taxmyphage-data-tsv", default=None, help="Optional data TSV to merge TaxMyPhage results into. Default: outdir/<DATE>_data.tsv")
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

    # Parse and filter GenBank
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

    # Write combined FASTAs + per-accession FASTA into GenomesDB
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
) -> Dict[str, object]:
    genomesdb_index = build_genomesdb_index(genomesdb)
    written_all = 0
    written_no_refseq = 0
    missing_fastas: List[str] = []

    with fasta_all.open("w", encoding="utf-8") as fa_all, fasta_no_refseq.open("w", encoding="utf-8") as fa_nr:
        for acc_raw in df["Accession"].astype(str).tolist():
            acc = canonical_accession(acc_raw)
            fasta_path = genomesdb_index.get(acc, {}).get("fasta")
            if fasta_path is None or not fasta_path.exists():
                missing_fastas.append(acc)
                continue

            records = list(SeqIO.parse(str(fasta_path), "fasta"))
            if not records:
                missing_fastas.append(acc)
                continue

            SeqIO.write(records, fa_all, "fasta")
            written_all += len(records)

            if not is_refseq(acc):
                SeqIO.write(records, fa_nr, "fasta")
                written_no_refseq += len(records)

    return {
        "written_all": written_all,
        "written_no_refseq": written_no_refseq,
        "missing_fastas": missing_fastas,
    }


def export_outputs_stage(
    *,
    accepted: List[SeqRecord],
    date: str,
    outdir: Path,
    genomesdb: Path,
    make_mash: bool,
    force: bool,
    previous_data: Optional[pd.DataFrame] = None,
) -> Dict[str, object]:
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

    outputs_to_overwrite = [
        fasta_all, fasta_no_refseq, mash_out,
        tsv_main, tsv_no_refseq, website_table,
        vcontact_map, vcontact_proteins, vcontact_genus, vcontact_sub, vcontact_family, vcontact_lowest, vcontact_host,
        itol_genus, itol_sub, itol_family, itol_lowest, itol_host, itol_node, itol_length,
    ]
    if force:
        for f in outputs_to_overwrite:
            if f.exists() or f.is_symlink():
                f.unlink()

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
        df = pd.concat([previous_data, df], ignore_index=True, sort=False)
        df = df.drop_duplicates(subset=["Accession"], keep="last")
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
            "checkVrun", "taxmyphage run",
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

    merged_fasta_stats = write_merged_fastas(
        df=df,
        genomesdb=genomesdb,
        fasta_all=fasta_all,
        fasta_no_refseq=fasta_no_refseq,
    )
    eprint(f"[INFO] Wrote merged genome FASTA: {fasta_all}")
    eprint(f"[INFO] Wrote merged non-RefSeq FASTA: {fasta_no_refseq}")
    if merged_fasta_stats["missing_fastas"]:
        eprint(f"[WARNING] Accessions missing GenomesDB FASTA for merged FASTA export: {len(merged_fasta_stats['missing_fastas'])}")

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


def main() -> int:
    args = parse_args()
    ic = setup_debug(args.verbose)
    if ic:
        ic(args)

    date = today_stamp()
    outdir = Path(args.outdir) if args.outdir else Path(f"inphared_{date}")
    genomesdb = Path(args.genomesdb)
    previous_data_tsv = Path(args.previous_data_tsv).expanduser() if args.previous_data_tsv else None

    ensure_dir(outdir)
    ensure_dir(genomesdb)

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
        )
    except ValueError as ex:
        eprint(f"[FATAL] Could not read --previous-data-tsv: {ex}")
        return 2
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2

    if args.run_taxmyphage:
        try:
            run_taxmyphage_and_merge_stage(
                outdir=outdir,
                date=date,
                input_fasta=Path(args.taxmyphage_input_fasta).expanduser() if args.taxmyphage_input_fasta else None,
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
    args = build_db_argparser().parse_args()
    ic = setup_debug(args.verbose)
    if ic:
        ic(args)

    date = today_stamp()
    outdir = Path(args.outdir) if args.outdir else Path(f"inphared_{date}")
    genomesdb = Path(args.genomesdb)

    ensure_dir(outdir)
    ensure_dir(genomesdb)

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
    p = argparse.ArgumentParser(description="Export INPHARED tables and downstream annotation files.")
    p.add_argument("--gb", default=None, help="Path to the GenBank (.gb/.gbk) used to build the database.")
    p.add_argument("--accepted-tsv", default=None, help="Path to the accepted accession TSV.")
    p.add_argument("--accepted-manifest", default=None, help="Path to the accepted manifest TSV from stage 1.")
    p.add_argument("--genomesdb", default="GenomesDB", help="Directory containing per-genome FASTA and Prokka outputs.")
    p.add_argument("--previous-data-tsv", default=None, help="Previous run *_data.tsv to merge into final exported outputs.")
    p.add_argument("--outdir", default=None, help="Output directory. Default: inphared_<DATE> (UTC).")
    p.add_argument("--date-stamp", default=None, help="Override date stamp used in output filenames.")
    p.add_argument("--make-mash", action="store_true", help="Create MASH sketch from filtered genomes.")
    p.add_argument("--force", action="store_true", help="Overwrite export outputs for this run.")
    return p


def main_export_outputs() -> int:
    args = build_export_argparser().parse_args()

    gb_path = Path(args.gb).expanduser() if args.gb else None
    accepted_tsv = Path(args.accepted_tsv).expanduser() if args.accepted_tsv else None
    accepted_manifest = Path(args.accepted_manifest).expanduser() if args.accepted_manifest else None
    genomesdb = Path(args.genomesdb)
    previous_data_tsv = Path(args.previous_data_tsv).expanduser() if args.previous_data_tsv else None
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

    try:
        if accepted_manifest:
            accepted_df = read_accepted_manifest(accepted_manifest)
            accepted = []
            manifest_previous = accepted_df.drop(columns=["Is RefSeq", "Per FASTA Path", "Prokka Dir", "Prokka FAA Path", "Prokka GBK Path", "Prokka GBF Path"], errors="ignore")
        else:
            accepted = load_accepted_records_from_tsv(accepted_tsv, gb_path)
            manifest_previous = None
        previous_data = read_previous_data_frame(previous_data_tsv) if previous_data_tsv else None
        if manifest_previous is not None and not manifest_previous.empty:
            previous_data = pd.concat([previous_data, manifest_previous], ignore_index=True, sort=False) if previous_data is not None and not previous_data.empty else manifest_previous
        export_outputs_stage(
            accepted=accepted,
            date=date,
            outdir=outdir,
            genomesdb=genomesdb,
            make_mash=args.make_mash,
            force=args.force,
            previous_data=previous_data,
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

    eprint("[INFO] Export stage finished. Outputs written to:")
    eprint(f"  outdir:    {outdir}")
    eprint(f"  GenomesDB: {genomesdb}")
    return 0


def build_argparser() -> argparse.ArgumentParser:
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
