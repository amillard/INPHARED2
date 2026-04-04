# INPHARED Process Overview

This repository now supports both:

- a full end-to-end run
- separate staged runs for database build, Prokka, and export

The shared implementation lives in `inphared_lib.py`.

## Entry Points

- `inphared_CLI_0401206.py`
  Runs the full pipeline: build database -> Prokka -> export outputs.
- `inphared_build_db.py`
  Stage 1 only: build database assets from a GenBank input.
- `inphared_run_prokka.py`
  Stage 2 only: run Prokka on accepted genomes.
- `inphared_export_outputs.py`
  Stage 3 only: build final tables and downstream output files.

## Stage 1: Build Database

Command:

```bash
python inphared_build_db.py \
  --gb /path/to/input.gb \
  --outdir /path/to/outdir \
  --genomesdb /path/to/GenomesDB
```

What it does:

- reads an existing GenBank file from `--gb`, or downloads from EDirect if `--gb` is not provided
- parses GenBank records with Biopython
- filters records using the existing INPHARED filtering logic
- writes combined FASTA files
- writes one FASTA per accepted accession into `GenomesDB`
- writes accepted accession outputs for later stages

Outputs:

- `<DATE>_phages_downloaded_from_genbank.gb`
- `<DATE>.log`
- `<DATE>_accepted_accessions.tsv`
- `<DATE>_accepted_manifest.tsv`
- `GenomesDB/<ACC>.fasta`
- `outdir/<DATE>_genomes.fa`
- `outdir/<DATE>_genomes_excluding_refseq.fa`

### Accepted Manifest

The new manifest is the main handoff file between stages.

File:

- `<DATE>_accepted_manifest.tsv`

It contains:

- `Accession`
- core metadata already extracted from the GenBank record
- paths for expected per-accession assets, including:
  - per-genome FASTA
  - Prokka directory
  - expected Prokka `.faa`, `.gbk`, and `.gbf`

This avoids later stages having to reconstruct as much state from scratch.

## Stage 2: Run Prokka

Command:

```bash
python inphared_run_prokka.py \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB
```

Optional filter against an older run:

```bash
python inphared_run_prokka.py \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv
```

What it does:

- reads accepted accessions from the manifest
- builds a one-time index of `GenomesDB`
- runs Prokka only for accessions with a corresponding per-genome FASTA
- if `--previous-data-tsv` is provided, only runs Prokka for accessions not already present in the previous `Accession` column

Current skip behavior:

- if a Prokka output directory or marker output already exists and `--force` is not set, the genome is skipped

Important note:

- `--force` is the way to force a full rerun of Prokka outputs

## Stage 3: Export Outputs

Command:

```bash
python inphared_export_outputs.py \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --outdir /path/to/outdir \
  --date-stamp 3Apr2026
```

Optional merge with a previous data table:

```bash
python inphared_export_outputs.py \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv \
  --outdir /path/to/outdir \
  --date-stamp 3Apr2026
```

What it does:

- builds summary rows for newly accepted genomes
- optionally merges those with a previous `*_data.tsv`
- deduplicates by `Accession`, keeping the newer row on overlap
- backfills Prokka-derived metrics from `GenomesDB` where needed
- writes all final output files

Outputs include:

- `<DATE>_data.tsv`
- `<DATE>_data_excluding_refseq.tsv`
- `<DATE>_millardlab_website_table.txt`
- `<DATE>_vConTACT2_gene_to_genome.csv`
- `<DATE>_vConTACT2_proteins.faa`
- `<DATE>_vConTACT2_*_annotations.tsv`
- `<DATE>_itol_*_annotations.txt`

### Previous Data Merge

If `--previous-data-tsv` is provided during export:

- rows from the older table are included in the new final outputs
- new rows from the current run are added
- if the same accession exists in both, the current run wins

Protein and vConTACT2 exports are rebuilt from `GenomesDB` where `.faa` files exist.

## MASH

MASH is still active in the export stage.

Use:

```bash
--make-mash
```

This runs:

```bash
mash sketch -i -s 1000 outdir/<DATE>_genomes.fa
```

Output:

- `outdir/<DATE>_genomes.fa.msh`

## Speed Improvements Already Added

Two speed-oriented changes are now in place:

1. Rich accepted manifest
   Later stages can use a structured manifest rather than relying only on a plain accession list.

2. `GenomesDB` indexing
   Prokka and export now build a one-time index of `GenomesDB` instead of probing thousands of accession paths repeatedly.

## Typical Current Workflow

### Full pipeline

```bash
python inphared_CLI_0401206.py \
  --genomesdb /path/to/GenomesDB \
  --gb /path/to/input.gb \
  --previous-data-tsv /path/to/17Mar2026_data.tsv
```

### Staged pipeline

```bash
python inphared_build_db.py \
  --gb /path/to/input.gb \
  --outdir /path/to/inphared_3Apr2026 \
  --genomesdb /path/to/GenomesDB

python inphared_run_prokka.py \
  --accepted-manifest /path/to/inphared_3Apr2026/3Apr2026_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv

python inphared_export_outputs.py \
  --accepted-manifest /path/to/inphared_3Apr2026/3Apr2026_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv \
  --outdir /path/to/inphared_3Apr2026 \
  --date-stamp 3Apr2026
```

## Current Design Intent

The current design is optimized for:

- clearer separation between data acquisition, annotation, and reporting
- easier reruns of only one stage
- easier comparison against a previous INPHARED data table
- better scaling than the original single monolithic `main()` flow

It is still a file-based pipeline rather than a workflow-engine pipeline, but it is now much easier to run incrementally.
