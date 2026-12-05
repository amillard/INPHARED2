# INPHARED monthly update guide

This guide makes a new monthly release from genomes downloaded since the last
release. It assumes the August 2026 release has already been processed and is
available as `inphared_10Aug2026`.

The example uses `13Sep2026`. Change that one date for the next release.

## Before starting

From the INPHARED checkout, update the code and ensure the command is
available:

```bash
cd /path/to/INPHARED2
git pull origin main
inphared --help
```

If `inphared` is not found, install this checkout once in the active Python
environment:

```bash
python -m pip install -e .
```

Set the paths for this release. Edit the include/exclude paths to match your
own files.

```bash
run_date=13Sep2026
outdir=inphared_${run_date}
genomesdb=~/shared/GenomesDB/GenomesDB
previous=inphared_10Aug2026/10Aug2026_data.tsv
include=/path/to/inclusion_list.txt
exclude=/path/to/exclusion_list.txt
```

## 1. Download recent GenBank records

Use 35 days rather than exactly one month to catch records that arrived late
at NCBI. Confirm the actual generated `.gb` filename before the next step.

```bash
python scripts/maintenance/download_recent_phage_genbank.py \
  --days 35 \
  --outdir "$outdir"

ls -lh "$outdir"/*.gb
```

## 2. Build the accepted-genome manifest and GenomesDB FASTAs

Replace `13Sep2026_35days.gb` below if the downloaded GenBank filename differs.

```bash
inphared build-db \
  --gb "$outdir/${run_date}_35days.gb" \
  --outdir "$outdir" \
  --genomesdb "$genomesdb" \
  --include "$include" \
  --exclude "$exclude"
```

This creates:

```text
inphared_13Sep2026/13Sep2026_accepted_manifest.tsv
```

## 3. Run Prokka for genomes missing an annotation

Choose values appropriate for the server. `--jobs 1 --cpus 12` gives one
Prokka task twelve CPU threads; do not multiply both values beyond the CPU
allocation.

```bash
inphared run-prokka \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --jobs 1 \
  --cpus 12
```

## 4. Export the updated release

Use the August TSV as prior release data. This brings forward the existing
release rows while incorporating the newly accepted genomes.

```bash
inphared export \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --previous-data-tsv "$previous" \
  --make-mash
```

This also creates a MASH sketch of the full exported genome FASTA:

```text
inphared_13Sep2026/13Sep2026_genomes.fa.msh
```

## 5. Carry forward CheckV and TaxMyPhage annotations

These commands copy only existing prior annotation values into currently blank
fields. They do not add old sequences to the FASTA.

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

## 6. Run downstream tools only for missing values

Each command first writes a subset FASTA from rows missing its result, then
runs the tool and merges the output into both INPHARED data TSVs.

### CheckV

Activate the environment that contains CheckV first, if needed. Do not pass
`--previous-data-tsv` here.

```bash
inphared run-checkv \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --checkv-database ~/checkv-db-v1.5 \
  --checkv-threads 12 \
  --checkv-remove-tmp
```

This creates `${run_date}_genomes_missing_checkv.fa` and selects blank
`checkVrun` values. If a previous CheckV attempt failed and its output folder
exists, inspect the failure first; use `--force` only when you intentionally
want to replace `checkv_end_to_end/`.

### TaxMyPhage

Activate the environment that contains TaxMyPhage first, if needed.

```bash
inphared run-taxmyphage \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --taxmyphage-threads 12
```

This creates `${run_date}_genomes_missing_taxmyphage.fa` and selects blank
`taxmyphage run` values.

### PhageLeads

The PhageLeads directory must contain both `phageleads_parallel.py` and its
`*16.json` model files. The script locates those JSON files beside itself, so
no separate JSON directory argument is required.

```bash
inphared run-phageleads \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --phageleads-script ~/PhageLeads/phageleads_parallel.py \
  --phageleads-python python3 \
  --phageleads-jobs 15
```

This creates `${run_date}_genomes_missing_phageleads.fa` and selects blank
`phageleads_lifestyle` values. Use a jobs value below the number of allocated
CPU cores and reduce it if memory becomes limiting.

## 7. Basic completion checks

Check that the expected output tables exist and count non-empty run flags:

```bash
ls -lh "$outdir/${run_date}_data.tsv" \
       "$outdir/${run_date}_data_excluding_refseq.tsv"

awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="checkVrun") c=i; next} $c!="" {n++} END {print "CheckV completed:", n+0}' "$outdir/${run_date}_data.tsv"
awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="taxmyphage run") c=i; next} $c!="" {n++} END {print "TaxMyPhage completed:", n+0}' "$outdir/${run_date}_data.tsv"
awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="phageleads run") c=i; next} $c!="" {n++} END {print "PhageLeads completed:", n+0}' "$outdir/${run_date}_data.tsv"
```
