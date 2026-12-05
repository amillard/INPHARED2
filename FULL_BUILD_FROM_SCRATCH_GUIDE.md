# INPHARED full build from scratch guide

This guide creates a completely new INPHARED release with no prior INPHARED
data carried forward. It downloads all available phage GenBank records, builds
a new GenomesDB, runs annotation, exports a clean FASTA/table/MASH sketch, and
runs the downstream tools.

The example uses `13Sep2026`. Change that one date for a real release.

## 1. Create and prepare the INPHARED environment

Use Python 3.10 or newer. From a fresh checkout:

```bash
git clone https://github.com/amillard/INPHARED2.git
cd INPHARED2

python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .

inphared --help
```

For later runs, reactivate the environment and update the code:

```bash
cd /path/to/INPHARED2
source .venv/bin/activate
git pull origin main
```

The main INPHARED environment needs Biopython, pandas, and tqdm; the editable
installation above installs them. External tools are installed separately.

## 2. Install or verify external tools

The workflow uses EDirect for downloading, Prokka for annotation, MASH for a
sketch, and optionally CheckV, TaxMyPhage, and PhageLeads. Make each required
executable available in the shell `PATH` before its corresponding stage.

```bash
esearch -version
prokka --version
mash --version
```

For CheckV, use a Python 3.10+ environment and download its database once:

```bash
mamba create -n checkv -c conda-forge -c bioconda python=3.11 checkv=1.1.1
conda activate checkv
checkv download_database ~/checkv-db-v1.5
checkv --version
```

You can activate the CheckV environment only for the CheckV stage, then return
to the INPHARED environment. TaxMyPhage and PhageLeads likewise need their own
working installation and must be on `PATH` (or supplied by their full path).

## 3. Define run locations

Use a new GenomesDB directory for this clean build. Do not point it at an older
GenomesDB if you want an entirely separate database.

```bash
run_date=13Sep2026
outdir=inphared_all_${run_date}
genomesdb=~/shared/GenomesDB/GenomesDB_all_${run_date}
include=/path/to/inclusion_list.txt
exclude=/path/to/exclusion_list.txt
mkdir -p "$outdir" "$genomesdb"
```

## 4. Download all phage GenBank records

The downloader uses a date window. Forty-eight years is approximately 17,532
days and is sufficient for an all-history practical download as of 2026.

```bash
python scripts/maintenance/download_recent_phage_genbank.py \
  --days 17532 \
  --outdir "$outdir"

ls -lh "$outdir"/*.gb
```

Confirm the name of the resulting `.gb` file. In the commands below it is
shown as `${run_date}_17532days.gb`; replace that filename if yours differs.

## 5. Build the accepted-genome manifest and GenomesDB FASTAs

This applies your inclusion/exclusion lists, creates the accepted manifest, and
writes one FASTA per accepted accession into the new GenomesDB.

```bash
inphared build-db \
  --gb "$outdir/${run_date}_17532days.gb" \
  --outdir "$outdir" \
  --genomesdb "$genomesdb" \
  --include "$include" \
  --exclude "$exclude"
```

Expected handoff file:

```text
inphared_all_13Sep2026/13Sep2026_accepted_manifest.tsv
```

## 6. Run Prokka

Prokka runs only for accessions that lack an existing `.gbk` or `.gbf` file.
An empty accession directory does not count as completed annotation.

```bash
inphared run-prokka \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --jobs 1 \
  --cpus 12
```

Use resource values suitable for the server. Keep the total CPU use
approximately `jobs × cpus` within your allocation.

## 7. Export a clean release and create the MASH sketch

Do not use `--previous-data-tsv` in a clean from-scratch build. This makes a
FASTA containing only the current accepted genomes.

```bash
inphared export \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --make-mash
```

Key outputs include:

```text
inphared_all_13Sep2026/13Sep2026_data.tsv
inphared_all_13Sep2026/13Sep2026_data_excluding_refseq.tsv
inphared_all_13Sep2026/13Sep2026_genomes.fa
inphared_all_13Sep2026/13Sep2026_genomes.fa.msh
```

## 8. Run CheckV

Activate the CheckV environment if necessary. The stage selects rows with blank
`checkVrun`, writes `${run_date}_genomes_missing_checkv.fa`, runs CheckV, and
merges the results into both INPHARED data TSVs.

```bash
conda activate checkv

inphared run-checkv \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --checkv-database ~/checkv-db-v1.5 \
  --checkv-threads 12 \
  --checkv-remove-tmp
```

If a CheckV attempt fails, inspect its error before trying again. Add `--force`
only to discard and recreate `$outdir/checkv_end_to_end/`; it does not remove
the INPHARED tables or FASTA.

## 9. Run TaxMyPhage

Activate the environment containing TaxMyPhage, if separate. This stage selects
blank `taxmyphage run` rows and writes
`${run_date}_genomes_missing_taxmyphage.fa` before analysis.

```bash
inphared run-taxmyphage \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --taxmyphage-threads 12
```

If needed, provide the executable explicitly:

```bash
--taxmyphage-bin /full/path/to/taxmyphage
```

## 10. Run PhageLeads

PhageLeads selects blank `phageleads_lifestyle` rows and writes
`${run_date}_genomes_missing_phageleads.fa`. The directory containing
`phageleads_parallel.py` must also contain the `*16.json` model files; the
script discovers them beside itself.

```bash
inphared run-phageleads \
  --accepted-manifest "$outdir/${run_date}_accepted_manifest.tsv" \
  --genomesdb "$genomesdb" \
  --outdir "$outdir" \
  --date-stamp "$run_date" \
  --phageleads-script ~/PhageLeads/phageleads_parallel.py \
  --phageleads-python python3 \
  --phageleads-jobs 12
```

Set jobs below the CPU allocation and reduce it if memory becomes limiting.
The default lifestyle-only behavior avoids optional Abricate searches. Add
`--phageleads-include-abricate` only if you have Abricate and its databases
installed.

## 11. Completion checks

```bash
ls -lh "$outdir/${run_date}_data.tsv" \
       "$outdir/${run_date}_data_excluding_refseq.tsv" \
       "$outdir/${run_date}_genomes.fa" \
       "$outdir/${run_date}_genomes.fa.msh"

awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="checkVrun") c=i; next} $c!="" {n++} END {print "CheckV completed:", n+0}' "$outdir/${run_date}_data.tsv"
awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="taxmyphage run") c=i; next} $c!="" {n++} END {print "TaxMyPhage completed:", n+0}' "$outdir/${run_date}_data.tsv"
awk -F '\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="phageleads run") c=i; next} $c!="" {n++} END {print "PhageLeads completed:", n+0}' "$outdir/${run_date}_data.tsv"
```

At the end, retain the resulting `*_data.tsv`, `*_genomes.fa`, `.msh`, and
GenomesDB as the reference release for the next monthly-update workflow.
