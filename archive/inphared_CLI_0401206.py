#!/usr/bin/env python3
"""
ARCHIVED LEGACY CLI — NOT USED BY THE CURRENT WORKFLOW.

Retained for reproducing historical runs only. Use ``inphared_CLI.py`` for
new work.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from inphared_lib import (
    accepted_accessions_from_records,
    build_database_from_genbank,
    DEFAULT_CHECKV_DATABASE,
    ensure_dir,
    eprint,
    export_outputs_stage,
    read_previous_data_frame,
    read_accessions_from_data_tsv,
    resolve_input_path,
    run_checkv_stage,
    run_taxmyphage_and_merge_stage,
    run_prokka_stage,
    setup_debug,
    today_stamp,
    warn_missing_inclusion_accessions,
)


def build_argparser() -> argparse.ArgumentParser:
    """Build the historical all-in-one CLI parser retained for reference use."""
    parser = argparse.ArgumentParser(
        description=(
            "Run selected INPHARED stages. By default this CLI does not run the "
            "pipeline unless one or more stage flags are provided."
        )
    )
    parser.add_argument("--outdir", default=None, help="Output directory. Default: inphared_<DATE> (UTC).")
    parser.add_argument("--genomesdb", default="GenomesDB", help="Directory for per-genome FASTA/Prokka outputs.")
    parser.add_argument("--gb", default=None, help="Path to existing GenBank (.gb/.gbk). Will be symlinked into outdir.")
    parser.add_argument("--include", default="inclusion_list.txt", help="Inclusion list file (one accession per line). Default: inclusion_list.txt")
    parser.add_argument("--exclude", default="exclusion_list.txt", help="Exclusion list file (one accession per line). Default: exclusion_list.txt")
    parser.add_argument("--previous-data-tsv", default=None, help="Previous run *_data.tsv.")
    parser.add_argument("--cpus", type=int, default=4, help="Threads per Prokka run. Default 4.")
    parser.add_argument("--jobs", type=int, default=1, help="Number of genomes to run Prokka on concurrently. Default 1.")
    parser.add_argument("--no-annotation", action="store_true", help="Run Prokka with --noanno (gene calling only).")
    parser.add_argument("--make-mash", action="store_true", help="Create MASH sketch from filtered genomes.")
    parser.add_argument("--checkv-input-fasta", default=None, help="Optional FASTA to send to CheckV. Default: outdir/<DATE>_genomes.fa if no previous data, otherwise outdir/<DATE>_genomes_new_to_genomesdb.fa")
    parser.add_argument("-d", "--checkv-database", default=DEFAULT_CHECKV_DATABASE, help=f"CheckV database path. Default: {DEFAULT_CHECKV_DATABASE}")
    parser.add_argument("--checkv-threads", type=int, default=12, help="Threads to pass to CheckV. Default 12.")
    parser.add_argument("--checkv-remove-tmp", action="store_true", help="Pass --remove_tmp to CheckV.")
    parser.add_argument("--checkv-bin", default="checkv", help="Path to CheckV executable. Default: checkv")
    parser.add_argument("--taxmyphage-input-fasta", default=None, help="Optional FASTA to send to TaxMyPhage. Default: outdir/<DATE>_genomes.fa if no previous data, otherwise outdir/<DATE>_genomes_new_to_previous_data_for_taxmyphage.fa")
    parser.add_argument("--taxmyphage-data-tsv", default=None, help="Optional data TSV to merge TaxMyPhage results into. Default: outdir/<DATE>_data.tsv")
    parser.add_argument("--taxmyphage-bin", default="taxmyphage", help="Path to TaxMyPhage executable. Default: taxmyphage")
    parser.add_argument("--taxmyphage-threads", type=int, default=12, help="Threads to pass to TaxMyPhage. Default 12.")
    parser.add_argument("--taxmyphage-figures", action="store_true", help="Allow TaxMyPhage to generate figures. Default is off.")
    parser.add_argument("--force", action="store_true", help="Overwrite outputs for this run.")
    parser.add_argument("--verbose", action="store_true", help="Verbose debugging (enables icecream if installed).")
    parser.add_argument("--build-db", action="store_true", help="Run the database build stage only.")
    parser.add_argument("--run-prokka", action="store_true", help="Run the Prokka stage only.")
    parser.add_argument("--export-outputs", action="store_true", help="Run the export stage only.")
    parser.add_argument("--run-checkv", action="store_true", help="Run CheckV after export and merge checkv_* columns into the data TSV.")
    parser.add_argument("--run-taxmyphage", action="store_true", help="Run TaxMyPhage after export and merge taxmyphage_* columns into the data TSV.")
    parser.add_argument(
        "--pipeline",
        action="store_true",
        help="Run build-db, Prokka, and export sequentially.",
    )
    return parser


def main() -> int:
    """Run the selected historical stages in sequence from one CLI invocation."""
    parser = build_argparser()
    args = parser.parse_args()
    ic = setup_debug(args.verbose)
    if ic:
        ic(args)

    if args.pipeline:
        args.build_db = True
        args.run_prokka = True
        args.export_outputs = True

    if not any((args.build_db, args.run_prokka, args.export_outputs, args.run_checkv, args.run_taxmyphage)):
        parser.print_help()
        return 0

    date = today_stamp()
    outdir = Path(args.outdir) if args.outdir else Path(f"inphared_{date}")
    genomesdb = Path(args.genomesdb)
    previous_data_tsv = Path(args.previous_data_tsv).expanduser() if args.previous_data_tsv else None
    include_path = resolve_input_path(Path(args.include)) if args.include else None

    ensure_dir(outdir)
    ensure_dir(genomesdb)

    try:
        warn_missing_inclusion_accessions(include_path, previous_data_tsv)
    except ValueError as ex:
        eprint(f"[FATAL] Could not read --previous-data-tsv: {ex}")
        return 2
    except FileNotFoundError as ex:
        eprint(f"[FATAL] {ex}")
        return 2

    accepted = None

    if args.build_db:
        try:
            db_state = build_database_from_genbank(
                args=args,
                date=date,
                outdir=outdir,
                genomesdb=genomesdb,
                ic=ic,
            )
        except FileNotFoundError as ex:
            eprint(f"[FATAL] {ex}")
            return 2
        except Exception as ex:
            eprint(f"[FATAL] Could not build database from GenBank: {ex}")
            return 2
        accepted = db_state["accepted"]

    if args.run_prokka:
        if accepted is None:
            eprint("[FATAL] --run-prokka requires --build-db in this CLI. Use --pipeline or run the stage script directly.")
            return 2
        try:
            previous_accessions = read_accessions_from_data_tsv(previous_data_tsv) if previous_data_tsv else None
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
        except Exception as ex:
            eprint(f"[FATAL] Could not run Prokka stage: {ex}")
            return 2

    if args.export_outputs:
        if accepted is None:
            eprint("[FATAL] --export-outputs requires --build-db in this CLI. Use --pipeline or run the stage script directly.")
            return 2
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
        except Exception as ex:
            eprint(f"[FATAL] Could not export outputs: {ex}")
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

    if args.run_checkv:
        try:
            run_checkv_stage(
                outdir=outdir,
                date=date,
                input_fasta=Path(args.checkv_input_fasta).expanduser() if args.checkv_input_fasta else None,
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

    eprint("[INFO] Finished selected CLI stages. Outputs written to:")
    eprint(f"  outdir:    {outdir}")
    eprint(f"  GenomesDB: {genomesdb}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
