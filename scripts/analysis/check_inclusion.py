#!/usr/bin/env python3
"""Check inclusion-list accessions against NCBI esummary metadata."""

import argparse
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET


def chunked(seq, size):
    """Yield fixed-size chunks for batched NCBI requests."""
    for i in range(0, len(seq), size):
        yield seq[i:i + size]


def read_accessions(path):
    """Read one accession per non-empty line from a text file."""
    accs = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                accs.append(line)
    return accs


def esummary_nuccore(acc_chunk, email=None, tool="acc_length_check"):
    """Fetch esummary XML for a batch of nuccore accessions."""
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
    params = {
        "db": "nuccore",
        "id": ",".join(acc_chunk),
        "retmode": "xml",
        "version": "2.0",
        "tool": tool,
    }
    if email:
        params["email"] = email

    url = base + "?" + urllib.parse.urlencode(params)

    with urllib.request.urlopen(url) as resp:
        xml_text = resp.read()

    return ET.fromstring(xml_text)


def extract_docsum_fields(root):
    """Extract accession, length, title, and organism fields from esummary XML."""
    records = []

    for ds in root.findall(".//DocumentSummary"):
        uid = ds.attrib.get("uid", "")
        accession = ""
        title = ""
        organism = ""
        slen = ""

        acc_el = ds.find("AccessionVersion")
        if acc_el is not None and acc_el.text:
            accession = acc_el.text.split(".")[0]

        title_el = ds.find("Title")
        if title_el is not None and title_el.text:
            title = title_el.text

        org_el = ds.find("Organism")
        if org_el is not None and org_el.text:
            organism = org_el.text

        slen_el = ds.find("Length")
        if slen_el is not None and slen_el.text:
            slen = slen_el.text

        records.append({
            "uid": uid,
            "accession": accession,
            "title": title,
            "organism": organism,
            "length": int(slen) if slen.isdigit() else None
        })

    return records


def looks_viral(title, organism):
    """Apply a lightweight viral-title heuristic used by this validation helper."""
    text = f"{title} {organism}".lower()
    viral_terms = [
        "virus",
        "phage",
        "viridae",
        "virinae",
        "caudoviricetes",
        "bacteriophage"
    ]
    return any(term in text for term in viral_terms)


def main():
    """Print a small inclusion-list report using live NCBI metadata."""
    parser = argparse.ArgumentParser(
        description="Check a list of accessions against NCBI nuccore and report viral genomes >100 kb"
    )
    parser.add_argument("accessions", help="Text file with one accession per line")
    parser.add_argument("-o", "--output", default="viral_gt100kb.tsv",
                        help="Output TSV file [viral_gt100kb.tsv]")
    parser.add_argument("--email", default=None,
                        help="Email to pass to NCBI E-utilities")
    parser.add_argument("--chunk-size", type=int, default=100,
                        help="Number of accessions per ESummary request [100]")
    parser.add_argument("--sleep", type=float, default=0.4,
                        help="Seconds to sleep between requests [0.4]")
    args = parser.parse_args()

    accs = read_accessions(args.accessions)
    if not accs:
        print("No accessions found.", file=sys.stderr)
        sys.exit(1)

    all_records = []

    for chunk in chunked(accs, args.chunk_size):
        root = esummary_nuccore(chunk, email=args.email)
        all_records.extend(extract_docsum_fields(root))
        time.sleep(args.sleep)

    kept = []
    seen = set()

    for rec in all_records:
        acc = rec["accession"]
        length = rec["length"]

        if not acc or acc in seen:
            continue
        seen.add(acc)

        if length is None or length <= 100000:
            continue

        if not looks_viral(rec["title"], rec["organism"]):
            continue

        kept.append(rec)

    kept.sort(key=lambda x: x["length"], reverse=True)

    with open(args.output, "w") as out:
        out.write("Accession\tLength_bp\tOrganism\tTitle\n")
        for rec in kept:
            out.write(
                f"{rec['accession']}\t{rec['length']}\t{rec['organism']}\t{rec['title']}\n"
            )

    print(f"Checked {len(accs)} accessions")
    print(f"Found {len(kept)} viral/phage records >100 kb")
    print(f"Output written to: {args.output}")


if __name__ == "__main__":
    main()
