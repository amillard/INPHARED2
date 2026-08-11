# INPHARED Process Overview

This repository now supports both:

- a packaged CLI for the core staged workflow
- legacy wrapper scripts for compatibility
- older historical scripts that are still present but are not the preferred public interface

The current packaged implementation lives under `src/inphared/`.
The main shared stage logic is in `src/inphared/pipeline.py`.
The older `inphared_lib.py` remains as a legacy compatibility copy for
historical scripts. It is not used by the current workflow and must not receive
new feature work.

Supporting directories:

- `scripts/`
  Utility scripts, migration helpers, and standalone operational helpers that are not part of the packaged public CLI.
- `qc/`
  Quality-control and analysis scripts.
- `archive/`
  Historical entrypoints kept for reference only.

## Entry Points

Primary public entry points:

- `inphared build-db`
  Stage 1 only: build database assets from a GenBank input.
- `inphared run-prokka`
  Stage 2 only: run Prokka on accepted genomes.
- `inphared export`
  Stage 3 only: build final tables and downstream output files.
- `inphared run-checkv`
  Run CheckV and merge annotations into existing export TSVs without rebuilding the export.
- `inphared run-taxmyphage`
  Run TaxMyPhage and merge annotations into existing export TSVs without rebuilding the export.
- `inphared run-phatyp`
  Run PhaBOX PhaTYP and merge lytic/temperate lifestyle calls into existing export TSVs without rebuilding the export.
- `inphared run-phageleads`
  Run parallel PhageLeads and merge lytic/temperate lifestyle calls into existing export TSVs without rebuilding the export.
- `inphared merge-prior-checkv`
  Copy existing `checkv_*` values and `checkVrun` from an earlier data TSV into a clean export.
- `inphared merge-prior-taxmyphage`
  Copy existing `taxmyphage_*` values and `taxmyphage run` from an earlier data TSV into a clean export.

Compatibility wrappers:

- `python inphared_CLI.py`
  Wrapper around the packaged CLI.
- `python inphared_build_db.py`
  Wrapper around `inphared build-db`.
- `python inphared_run_prokka.py`
  Wrapper around `inphared run-prokka`.
- `python inphared_export_outputs.py`
  Wrapper around `inphared export`.

Legacy / historical scripts:

- `archive/inphared_CLI_0401206.py`
  Older full-pipeline entrypoint retained for reference only. Not the recommended interface for new users.

## Stage 1: Build Database

Preferred command:

```bash
inphared build-db \
  --gb /path/to/input.gb \
  --outdir /path/to/outdir \
  --genomesdb /path/to/GenomesDB
```

Compatibility wrapper:

```bash
python inphared_build_db.py \
  --gb /path/to/input.gb \
  --outdir /path/to/outdir \
  --genomesdb /path/to/GenomesDB
```

What it does:

- reads an existing GenBank file from `--gb`, or downloads from EDirect if `--gb` is not provided
- if `--gb` is provided but does not contain all inclusion-list accessions, fetches the missing inclusion accessions with EDirect and appends them into a supplemented GenBank file in `outdir`
- parses GenBank records with Biopython
- filters records using the existing INPHARED filtering logic
- writes combined FASTA files
- writes one FASTA per accepted accession into `GenomesDB`
- writes accepted accession outputs for later stages

Outputs:

- `<DATE>_phages_downloaded_from_genbank.gb`
- `<DATE>_missing_inclusion_accessions.gb`
- `<DATE>.log`
- `<DATE>_accepted_accessions.tsv`
- `<DATE>_accepted_manifest.tsv`
- `GenomesDB/<ACC>.fasta`
- `outdir/<DATE>_genomes.fa`
- `outdir/<DATE>_genomes_excluding_refseq.fa`

EDirect behavior:

- the pipeline uses `esearch`, `efilter`, and `efetch` through explicit subprocess piping
- accession tokens are validated before query construction
- the download path no longer relies on a `shell=True` pipeline string
- if the EDirect tools are unavailable, the build stage fails with a tool-not-found error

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

Preferred command:

```bash
inphared run-prokka \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB
```

This mode does not read `inclusion_list.txt`.

Compatibility wrapper:

```bash
python inphared_run_prokka.py \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB
```

Optional filter against an older run:

```bash
# ensure ./inclusion_list.txt exists for this mode
inphared run-prokka \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv
```

When `--previous-data-tsv` is used, the current implementation also reads `inclusion_list.txt`
from the working tree or package directory. Keep that file present even though `run-prokka`
does not expose an `--include` flag.

What it does:

- reads accepted accessions from the manifest
- builds a one-time index of `GenomesDB`
- runs Prokka only for accessions with a corresponding per-genome FASTA
- if `--previous-data-tsv` is provided, only runs Prokka for accessions not already present in the previous `Accession` column
- if `--previous-data-tsv` is provided, expects `inclusion_list.txt` to be available for inclusion-list validation

Current skip behavior:

- if a Prokka `.gbk` or `.gbf` output already exists and `--force` is not set, the genome is skipped
- a leftover output directory by itself does not count as a completed run

Important note:

- `--force` is the way to force a full rerun of Prokka outputs

## Stage 3: Export Outputs

Preferred command:

```bash
inphared export \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --outdir /path/to/outdir \
  --date-stamp 3Apr2026
```

Compatibility wrapper:

```bash
python inphared_export_outputs.py \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --outdir /path/to/outdir \
  --date-stamp 3Apr2026
```

Optional merge with a previous data table:

```bash
inphared export \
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
- can optionally run CheckV and/or TaxMyPhage after export and merge their results back into the final TSVs

Outputs include:

- `<DATE>_data.tsv`
- `<DATE>_data_excluding_refseq.tsv`
- `<DATE>_millardlab_website_table.txt`
- `<DATE>_vConTACT2_gene_to_genome.csv`
- `<DATE>_vConTACT2_proteins.faa`
- `<DATE>_vConTACT2_*_annotations.tsv`
- `<DATE>_itol_*_annotations.txt`

Optional annotation-status columns in the exported TSVs:

- `checkVrun`
- `taxmyphage run`
- `phatyp run`
- `phageleads run`

These act as compatibility/status fields showing whether the corresponding merge
step contributed annotations for a row in the exported data.

### Previous Data Merge

If `--previous-data-tsv` is provided during export:

- rows from the older table are included in the new final outputs
- new rows from the current run are added
- if the same accession exists in both, the current run wins
- status fields such as `checkVrun`, `taxmyphage run`, `phatyp run`, and `phageleads run` are preserved from the previous table when the current row leaves them blank

Protein and vConTACT2 exports are rebuilt from `GenomesDB` where `.faa` files exist.

### Automated CheckV And TaxMyPhage

The export stage can also run downstream annotation tools and merge the results
into the exported tables.

CheckV:

```bash
inphared export \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv \
  --outdir /path/to/outdir \
  --date-stamp 3Apr2026 \
  --run-checkv
```

TaxMyPhage:

```bash
inphared export \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv \
  --outdir /path/to/outdir \
  --date-stamp 3Apr2026 \
  --run-taxmyphage
```

Combined:

```bash
inphared export \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv \
  --outdir /path/to/outdir \
  --date-stamp 3Apr2026 \
  --run-checkv \
  --run-taxmyphage
```

Default input FASTA selection:

- if `--previous-data-tsv` is not provided, CheckV and TaxMyPhage default to `outdir/<DATE>_genomes.fa`
- if `--previous-data-tsv` is provided, CheckV defaults to `outdir/<DATE>_genomes_new_to_previous_data_for_checkv.fa`
- if `--previous-data-tsv` is provided, TaxMyPhage defaults to `outdir/<DATE>_genomes_new_to_previous_data_for_taxmyphage.fa`

Merge/status behavior:

- rows receiving merged CheckV output get `checkVrun = 1`
- rows receiving merged TaxMyPhage output get `taxmyphage run = 1`
- rows receiving merged PhaTYP output get `phatyp run = 1`
- rows receiving merged PhageLeads output get `phageleads run = 1`
- rows already present in the previous data table keep their prior `checkVrun`, `taxmyphage run`, `phatyp run`, and `phageleads run` values if a current run does not overwrite them

### Standalone PhaBOX PhaTYP

PhaTYP is intentionally standalone: it does not rebuild the export. It writes
`phatyp_results/final_prediction/phatyp_prediction.tsv` below the existing
output directory, then merges `phatyp_lifestyle`, `phatyp_score`, and
`phatyp_length` into the data TSVs. By default it selects only rows with a
blank `phatyp_lifestyle`; `--force` reruns all rows and replaces existing calls.

```bash
inphared run-phatyp \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --outdir /path/to/outdir \
  --date-stamp <DATE> \
  --phabox-bin ~/Documents/PhaBOX/conda-env/bin/phabox2 \
  --phabox-database ~/Documents/PhaBOX/phabox_db_v2_2 \
  --phatyp-threads 12
```

### Standalone parallel PhageLeads

PhageLeads runs separately from export and writes its combined summary to
`phageleads_results/phageleads_summary.tsv`. It fills only blank
`phageleads_lifestyle` values by default and uses lifestyle-only mode (`-L`),
so its parallel worker count is controlled with `--phageleads-jobs`.

```bash
inphared run-phageleads \
  --accepted-manifest /path/to/<DATE>_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --outdir /path/to/outdir \
  --date-stamp <DATE> \
  --phageleads-jobs 8
```

### Carrying prior CheckV and TaxMyPhage data into a clean export

For a new, clean genome FASTA, run export without `--previous-data-tsv`.
Then carry forward only the desired annotation columns into the new TSVs:

```bash
inphared merge-prior-checkv \
  --previous-data-tsv /path/to/older_data.tsv \
  --outdir /path/to/clean_outdir \
  --date-stamp <DATE>

inphared merge-prior-taxmyphage \
  --previous-data-tsv /path/to/older_data.tsv \
  --outdir /path/to/clean_outdir \
  --date-stamp <DATE>
```

The default is non-destructive: only blank target values are filled. Add
`--overwrite` only when you intentionally want older annotations to replace
values already present in the clean export.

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

### Packaged CLI

```bash
pip install -e .

inphared build-db \
  --gb /path/to/input.gb \
  --outdir /path/to/inphared_3Apr2026 \
  --genomesdb /path/to/GenomesDB

inphared run-prokka \
  --accepted-manifest /path/to/inphared_3Apr2026/3Apr2026_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv

inphared export \
  --accepted-manifest /path/to/inphared_3Apr2026/3Apr2026_accepted_manifest.tsv \
  --genomesdb /path/to/GenomesDB \
  --previous-data-tsv /path/to/17Mar2026_data.tsv \
  --outdir /path/to/inphared_3Apr2026 \
  --date-stamp 3Apr2026 \
  --run-checkv \
  --run-taxmyphage
```

### Compatibility wrappers

```bash
python inphared_CLI.py --help

python inphared_build_db.py \
  --gb /path/to/input.gb \
  --outdir /path/to/inphared_3Apr2026 \
  --genomesdb /path/to/GenomesDB
```

### Historical reference only

```bash
python archive/inphared_CLI_0401206.py \
  --genomesdb /path/to/GenomesDB \
  --gb /path/to/input.gb \
  --previous-data-tsv /path/to/17Mar2026_data.tsv
```

This older script is kept to document the previous one-shot workflow shape. New
usage should prefer the packaged CLI or the compatibility wrappers above.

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
