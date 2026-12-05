# INPHARED2

INPHARED2 is the Python workflow used to build, maintain, and distribute the
INPHARED bacteriophage genome database.

For most users, the simplest route is **not** to rebuild the database. Download
the latest public data table from the [INPHARED2 database
site](https://phagebank.uk/inphared2/), then use the supplied script to fetch
the matching genome assets from the public S3 repository.

## Quick start: download the published database

Download the current full data TSV from [phagebank.uk/inphared2](https://phagebank.uk/inphared2/),
then clone this repository and run:

```bash
git clone https://github.com/amillard/INPHARED2.git
cd INPHARED2

python scripts/downloaders/download_INPHARED_from_s3.py \
  --input /path/to/downloaded_INPHARED_data.tsv \
  --genomes-db "$HOME/Documents/GenomesDB" \
  --output download_report.tsv \
  --dry-run
```

The dry run reports which accessions are absent from the local `GenomesDB`.
When the report looks right, repeat without `--dry-run` to download them:

```bash
python scripts/downloaders/download_INPHARED_from_s3.py \
  --input /path/to/downloaded_INPHARED_data.tsv \
  --genomes-db "$HOME/Documents/GenomesDB" \
  --output download_report.tsv
```

The script reads the `Accession` column and ignores all other columns, so the
full TSV downloaded from the database site can be used directly. It downloads
the standard `.fna`, `.faa`, `.ffn`, `.gff`, and `.gbf` or `.gbk` assets from
the public S3 database into one directory per accession.

Requirements for this download route are Python 3 and `wget`. No Prokka,
CheckV, TaxMyPhage, or NCBI download tools are required.

### Download selected files instead of a local GenomesDB

`scripts/downloaders/INPHARED_Generic_Downloader.py` is an advanced downloader
for selected accessions. It can retrieve `.fna`, `.ffn`, `.faa`, `.gbf`/`.gbk`,
or `.gff` files and either write individual files or merge each requested format
into a local combined output. It requires `boto3` in addition to the standard
INPHARED dependencies.

### Start a completely new local database

Choose an empty destination directory and use the current TSV from the website:

```bash
mkdir -p "$HOME/Documents/INPHARED2_GenomesDB"

python scripts/downloaders/download_INPHARED_from_s3.py \
  --input "$HOME/Downloads/INPHARED2_data.tsv" \
  --genomes-db "$HOME/Documents/INPHARED2_GenomesDB" \
  --output "$HOME/Documents/INPHARED2_GenomesDB/initial_download_report.tsv"
```

### Update a database downloaded earlier

Download the newest full TSV from [the database site](https://phagebank.uk/inphared2/)
and point the same command at your existing `GenomesDB` directory:

```bash
python scripts/downloaders/download_INPHARED_from_s3.py \
  --input "$HOME/Downloads/INPHARED2_data_latest.tsv" \
  --genomes-db "$HOME/Documents/INPHARED2_GenomesDB" \
  --output "$HOME/Documents/INPHARED2_GenomesDB/update_download_report.tsv"
```

Only accession directories absent locally are downloaded. Existing local files
are left unchanged, so this is safe to rerun. The script is an additive
downloader; it does not delete genomes or replace existing annotations.

## Release annotations and MASH sketches

The current release table is listed at [phagebank.uk/inphared2](https://phagebank.uk/inphared2/).
Release-level annotation files and MASH sketches are published separately in
the [public INPHARED S3 release archive](https://s3.climb.ac.uk/millardlab-inphared/releases/).

Each release has its own directory. For a release date `<DATE>`, direct download
URLs use this pattern:

```text
https://s3.climb.ac.uk/millardlab-inphared/releases/<DATE>/<FILE>
```

For example, the MASH sketch is named `<DATE>_genomes.fa.msh`; iTOL annotation
files start with `<DATE>_itol_`; and vConTACT2 annotation files start with
`<DATE>_vConTACT2_`.

<!-- INPHARED_RELEASE_DOWNLOADS:START -->
### Latest published release files

Direct downloads for the latest published release, **29Nov2026**:

- [29Nov2026_data.tsv](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_data.tsv)
- [29Nov2026_data_excluding_refseq.tsv](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_data_excluding_refseq.tsv)
- [29Nov2026_genomes.fa.msh](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_genomes.fa.msh)
- [29Nov2026_itol_family_annotations.txt](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_itol_family_annotations.txt)
- [29Nov2026_itol_genus_annotations.txt](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_itol_genus_annotations.txt)
- [29Nov2026_itol_host_annotations.txt](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_itol_host_annotations.txt)
- [29Nov2026_itol_length_annotations.txt](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_itol_length_annotations.txt)
- [29Nov2026_itol_lowest_taxa_annotations.txt](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_itol_lowest_taxa_annotations.txt)
- [29Nov2026_itol_node_label_annotations.txt](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_itol_node_label_annotations.txt)
- [29Nov2026_itol_subfamily_annotations.txt](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_itol_subfamily_annotations.txt)
- [29Nov2026_millardlab_website_table.txt](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_millardlab_website_table.txt)
- [29Nov2026_vConTACT2_family_annotations.tsv](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_vConTACT2_family_annotations.tsv)
- [29Nov2026_vConTACT2_gene_to_genome.csv](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_vConTACT2_gene_to_genome.csv)
- [29Nov2026_vConTACT2_genus_annotations.tsv](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_vConTACT2_genus_annotations.tsv)
- [29Nov2026_vConTACT2_host_annotations.tsv](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_vConTACT2_host_annotations.tsv)
- [29Nov2026_vConTACT2_lowest_taxa_annotations.tsv](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_vConTACT2_lowest_taxa_annotations.tsv)
- [29Nov2026_vConTACT2_subfamily_annotations.tsv](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/29Nov2026_vConTACT2_subfamily_annotations.tsv)
- [CheckV quality summary](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/checkv_end_to_end/quality_summary.tsv)
- [PhageLeads summary](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/phageleads_results/phageleads_summary.tsv)
- [TaxMyPhage summary](https://s3.climb.ac.uk/millardlab-inphared/releases/29Nov2026/taxmyphage_results/Summary_taxonomy.tsv)
<!-- INPHARED_RELEASE_DOWNLOADS:END -->

## Repository layout

- `src/inphared/` — packaged pipeline and public CLI.
- `scripts/downloaders/` — public S3 database download tools.
- `scripts/s3/` — maintainer S3 upload tools.
- `scripts/analysis/` — optional search and protein-analysis utilities.
- `scripts/maintenance/` — recent GenBank acquisition and local maintenance helpers.
- `scripts/legacy/` — superseded standalone helpers retained for reference.
- `qc/` — quality-control helpers.
- `archive/` — historical reference scripts; do not use for new releases.

## Maintainer-only release workflow

> **Not for general database users.** The instructions below build and publish
> an INPHARED release. They require curation files, local compute resources,
> external bioinformatics tools, and (for publishing) configured S3 write
> access. General users should use the download sections above instead.

This workflow incorporates recent GenBank records into an INPHARED release. It
assumes that you have a previous release data table, a persistent local
`GenomesDB`, EDirect, Prokka, and the inclusion and exclusion lists from this
repository. CheckV, TaxMyPhage, and PhageLeads are optional downstream tools.

Install the Python package once in the active environment:

```bash
python -m pip install -e .
inphared --help
```

Set the paths for the new release. Use a date stamp without a leading zero,
such as `7Nov2026` rather than `07Nov2026`.

```bash
run_date=7Nov2026
outdir="inphared_update_${run_date}"
genomesdb="$HOME/Documents/GenomesDB"
previous="/path/to/previous_release_data.tsv"
checkv_db="$HOME/Documents/checkv-db-v1.5"

mkdir -p "$outdir"
```

### 1. Download recent GenBank records

Use a 30-day window for a strict monthly update, or a slightly longer window
(for example 35–40 days) to capture records delayed at NCBI. Any overlap with
the previous release is deduplicated later.

```bash
python scripts/maintenance/download_recent_phage_genbank.py \
  --days 30 \
  --outdir "$outdir"
```

This creates `$outdir/${run_date}_30days.gb` when run on the date in
`$run_date`.

### 2. Create accepted FASTAs and the handoff manifest

```bash
inphared build-db \
  --gb "$outdir/${run_date}_30days.gb" \
  --outdir "$outdir" \
  --genomesdb "$genomesdb" \
  --include inclusion_list.txt \
  --exclude exclusion_list.txt
```

The main handoff file is `<outdir>/<DATE>_accepted_manifest.tsv`.

### 3. Annotate only genomes new to the previous release

```bash
inphared run-prokka \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --previous-data-tsv "$previous" \
  --jobs 1 \
  --cpus 12
```

Do not use `--force` unless you intentionally need to replace existing Prokka
outputs.

### 4. Export the new release and run CheckV on new genomes

Run this while `checkv` and its database are available:

```bash
inphared export \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --previous-data-tsv "$previous" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --make-mash \
  --run-checkv \
  --checkv-database "$checkv_db" \
  --checkv-threads 12 \
  --checkv-remove-tmp
```

Key outputs include `<DATE>_data.tsv`, `<DATE>_genomes.fa`, vConTACT2 files,
iTOL annotations, and (when requested) a MASH sketch.

### 5. Carry forward older annotations

```bash
inphared merge-prior-checkv \
  --previous-data-tsv "$previous" \
  --outdir "$outdir" \
  --date-stamp "$run_date"

inphared merge-prior-taxmyphage \
  --previous-data-tsv "$previous" \
  --outdir "$outdir" \
  --date-stamp "$run_date"
```

### 6. Run TaxMyPhage and PhageLeads only on the new genomes

The CheckV export step creates a FASTA containing accessions absent from the
previous table. Reuse it to avoid reprocessing the entire database.

```bash
new_fasta="$outdir/${run_date}_genomes_new_to_previous_data_for_checkv.fa"

inphared run-taxmyphage \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --input-fasta "$new_fasta" \
  --taxmyphage-threads 12

inphared run-phageleads \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --input-fasta "$new_fasta" \
  --phageleads-script "$HOME/PhageLeads/phageleads_parallel.py" \
  --phageleads-python python3 \
  --phageleads-jobs 8
```

CheckV, TaxMyPhage, and PhageLeads automatically merge their results into both
exported data TSVs.

### 7. Publish release annotations and the MASH sketch to S3

Use the release uploader after finalising a release. It uploads the data TSVs,
iTOL and vConTACT2 annotation files, CheckV/TaxMyPhage/PhaTYP/PhageLeads
summaries when present, and the MASH sketch. It does **not** upload the very
large combined FASTAs or vConTACT2 protein FASTA unless explicitly requested.

Review the dry-run report first:

```bash
python scripts/s3/upload_release_annotations_to_s3.py \
  --release-dir "$outdir" \
  --date-stamp "$run_date"
```

Then publish public download objects:

```bash
python scripts/s3/upload_release_annotations_to_s3.py \
  --release-dir "$outdir" \
  --date-stamp "$run_date" \
  --execute \
  --public
```

The default destination is `s3://millardlab-inphared/releases/<DATE>/`. The
script never deletes objects and skips existing remote files unless
`--overwrite-existing` is supplied. Add `--include-genomes` and/or
`--include-proteins` only when those large FASTA files should also be released.
A successful `--execute --public` run also replaces the **Latest published
release files** block near the top of this README with direct HTTPS links to
every published artifact. Commit and push that README change to publish the
updated links on GitHub.

### Maintainer references

- [Monthly update guide](MONTHLY_UPDATE_GUIDE.md) — operational details and troubleshooting.
- [Process overview](PROCESS_OVERVIEW.md) — stage descriptions and file formats.
- [Full build guide](FULL_BUILD_FROM_SCRATCH_GUIDE.md) — rebuild from the historical GenBank collection.
