# INPHARED2

INPHARED2  is an overhaul of the original INPHARED , which now uses python rather than perl and scales with the increasing amount of data that is released




## Package Layout

This repository now includes a package-oriented layout under `src/inphared/` and
a `pyproject.toml` so it can be installed in editable mode during development:

```bash
pip install -e .
inphared --help
```

The packaged CLI currently exposes the core stages:

- `inphared build-db`
- `inphared run-prokka`
- `inphared export`
- `inphared run-checkv`
- `inphared run-taxmyphage`
- `inphared run-phatyp`
- `inphared run-phageleads`
- `inphared merge-prior-checkv`
- `inphared merge-prior-taxmyphage`

Current repository layout:

- `src/inphared/` contains the packaged pipeline code
- root `inphared_*.py` files are compatibility wrappers for the packaged stage entrypoints
- `scripts/` contains one-off utility, migration, and standalone helper scripts
- `qc/` contains quality-control and reporting helpers
- `archive/` contains historical entrypoints kept for reference

`inphared_lib.py` and `archive/` are retained as legacy reference code. They
are not used by the current workflow; new work should use the packaged CLI and
code under `src/inphared/`.

Current Prokka rerun behavior:

- a genome is skipped only if a Prokka `.gbk` or `.gbf` output already exists
- an output directory on its own does not count as a finished Prokka run
- `inphared run-prokka` does not take an `--include` argument, but if `--previous-data-tsv` is used the implementation still expects `inclusion_list.txt` to be present

Current annotation merge behavior during export:

- `--run-checkv` runs CheckV and merges `checkv_*` columns into the exported TSVs
- `--run-taxmyphage` runs TaxMyPhage and merges `taxmyphage_*` columns into the exported TSVs
- if `--previous-data-tsv` is not provided, both tools default to the full `outdir/<DATE>_genomes.fa`
- if `--previous-data-tsv` is provided, both tools default to a FASTA containing only accessions new relative to the previous data table
- `--previous-data-tsv` should point at the older stable table you want folded into the new export, for example `../Stable_data.tsv`
- the main output of `inphared export` is always `outdir/<DATE>_data.tsv`; this is the TSV that represents the current run
- if you also run TaxMyPhage, the TaxMyPhage annotations for the current run belong in `outdir/<DATE>_data.tsv`
- `--taxmyphage-data-tsv` is not the normal input for the export workflow; only set it when you intentionally want TaxMyPhage results merged into an additional second TSV as well
- for a normal incremental export, use `--previous-data-tsv ../Stable_data.tsv` and either omit `--taxmyphage-data-tsv` or set it to `outdir/<DATE>_data.tsv`
- `checkVrun` is set to `1` for rows merged from a CheckV run
- `taxmyphage run` is set to `1` for rows merged from a TaxMyPhage run
- `phatyp run` is set to `1` for rows merged from a PhaBOX PhaTYP run
- `phageleads run` is set to `1` for rows merged from a PhageLeads run
- existing `checkVrun`, `taxmyphage run`, `phatyp run`, and `phageleads run` values from the previous data table are preserved for older rows

PhaBOX PhaTYP is a merge-only standalone stage. It writes results under
`outdir/phatyp_results/` and adds `phatyp_lifestyle`, `phatyp_score`, and
`phatyp_length` to both export TSVs. By default it creates its input FASTA
from only rows where `phatyp_lifestyle` is blank; use `--force` to rerun and
replace all existing PhaTYP calls. PhaTYP reports `virulent` for the lytic
class and `temperate` for the temperate class.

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

PhageLeads is also available as a merge-only standalone stage. By default it
runs its lifestyle-only parallel script and fills only blank
`phageleads_lifestyle` values. It adds `phageleads_lifestyle` (lytic,
temperate, or unknown), `phageleads_problematic_genes`, and `phageleads run`.
Use `--phageleads-jobs` to choose the number of parallel genomes; add
`--phageleads-include-abricate` only when Abricate and its databases are ready.

```bash
inphared run-phageleads \
  --accepted-manifest inphared_25Jul2026/25Jul2026_accepted_manifest.tsv \
  --genomesdb ~/GenomesDB \
  --outdir inphared_25Jul2026 \
  --date-stamp 25Jul2026 \
  --phageleads-jobs 8
```

To preserve annotations while keeping a freshly rebuilt FASTA clean, first run
`inphared export` without `--previous-data-tsv`, then copy only prior tool
columns into the clean TSVs. These commands fill blank values by default;
`--overwrite` explicitly replaces current values.

```bash
inphared merge-prior-checkv \
  --previous-data-tsv /path/to/older_data.tsv \
  --outdir /path/to/clean_outdir \
  --date-stamp 10Aug2026

inphared merge-prior-taxmyphage \
  --previous-data-tsv /path/to/older_data.tsv \
  --outdir /path/to/clean_outdir \
  --date-stamp 10Aug2026
```

Current GenBank acquisition behavior during build-db:

- if `--gb` is not provided, the pipeline downloads GenBank records from NCBI with EDirect
- if `--gb` is provided, the pipeline uses that file as the primary input
- if `--gb` is provided but some inclusion-list accessions are missing from that file, the pipeline fetches those missing accessions with EDirect and appends them into a supplemented GenBank file in the run output directory
- EDirect downloads now run through explicit subprocess piping of `esearch`, `efilter`, and `efetch`, not a `shell=True` command string

The legacy compatibility wrappers remain at the repo root, while non-core
utility scripts have been moved into `scripts/`, `qc/`, and `archive/`.

Current documentation for how the pipeline works, which commands to run, and what files are produced is in the top-level [README.md](/home/andrew/Documents/INPAHRED_2/README.md).

Key outputs documented there include:

- `outdir/<DATE>_accepted_genomes.gb`
- `outdir/<DATE>_genomes_new_to_genomesdb.fa`
- `outdir/<DATE>_data.tsv`
- `outdir/<DATE>_data_excluding_refseq.tsv`
- merged `taxmyphage_*` columns
- merged `checkv_*` columns
- compatibility status columns `checkVrun` and `taxmyphage run`
