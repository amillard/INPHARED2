#!/usr/bin/env python3
"""Public INPHARED command-line interface."""

from __future__ import annotations

import sys
from typing import Callable

from inphared.stages.build_db import main as build_db_main
from inphared.stages.checkv import main as checkv_main
from inphared.stages.export import main as export_main
from inphared.stages.prokka import main as prokka_main
from inphared.stages.phatyp import main as phatyp_main
from inphared.stages.phageleads import main as phageleads_main
from inphared.stages.taxmyphage import main as taxmyphage_main
from inphared.stages.merge_prior_checkv import main as merge_prior_checkv_main
from inphared.stages.merge_prior_taxmyphage import main as merge_prior_taxmyphage_main
Subcommand = Callable[[list[str] | None], int]

COMMANDS: dict[str, tuple[str, Subcommand]] = {
    "build-db": ("Build database assets from GenBank input.", build_db_main),
    "run-prokka": ("Run Prokka for accepted genomes.", prokka_main),
    "export": ("Export INPHARED tables and downstream files.", export_main),
    "run-checkv": ("Run CheckV and merge into existing export tables.", checkv_main),
    "run-taxmyphage": ("Run TaxMyPhage and merge into existing export tables.", taxmyphage_main),
    "run-phatyp": ("Run PhaBOX PhaTYP and merge lifestyle calls into existing export tables.", phatyp_main),
    "run-phageleads": ("Run parallel PhageLeads and merge lifestyle calls into existing export tables.", phageleads_main),
    "merge-prior-checkv": ("Copy prior CheckV annotations into clean export tables.", merge_prior_checkv_main),
    "merge-prior-taxmyphage": ("Copy prior TaxMyPhage annotations into clean export tables.", merge_prior_taxmyphage_main),
}


def print_help() -> None:
    """Render lightweight top-level help without consuming stage-specific flags."""
    print("usage: inphared [-h] COMMAND ...")
    print()
    print("INPHARED pipeline CLI.")
    print()
    print("positional arguments:")
    print("  COMMAND")
    for name, (help_text, _) in COMMANDS.items():
        print(f"    {name:<11} {help_text}")
    print()
    print("options:")
    print("  -h, --help  show this help message and exit")


def main(argv: list[str] | None = None) -> int:
    """Dispatch the selected subcommand while leaving its argv untouched."""
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in {"-h", "--help"}:
        print_help()
        return 0

    command = argv[0]
    entry = COMMANDS.get(command)
    if entry is None:
        print(f"inphared: error: unknown command: {command}", file=sys.stderr)
        print_help()
        return 2

    _, handler = entry
    return handler(argv[1:])


if __name__ == "__main__":
    raise SystemExit(main())
