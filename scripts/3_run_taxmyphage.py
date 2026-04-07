#!/usr/bin/env python3
"""Legacy helper to run TaxMyPhage on a combined FASTA file."""

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path

from icecream import ic


def parse_args():
    """Parse CLI arguments for the legacy TaxMyPhage launcher."""
    parser = argparse.ArgumentParser(
        description=(
            "Run TaxMyPhage on an input FASTA file using a specified conda environment."
        )
    )
    parser.add_argument(
        "-i",
        "--input",
        default="new_Genomes.fasta",
        help="Input FASTA file (default: new_Genomes.fasta)",
    )
    parser.add_argument(
        "-e",
        "--env",
        default="taxmyphage",
        help="Conda environment name to use (default: taxmyphage)",
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=12,
        help="Number of threads to pass to TaxMyPhage (default: 12)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print the command but do not run it.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable icecream debug output.",
    )
    return parser.parse_args()


def die(message: str, exit_code: int = 1) -> None:
    """Exit with a concise fatal message."""
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(exit_code)


def build_command(input_fasta: str, env_name: str, threads: int) -> str:
    """Build the shell command used to activate the environment and run TaxMyPhage."""
    quoted_input = shlex.quote(input_fasta)
    quoted_env = shlex.quote(env_name)

    command = (
        "source $(conda info --base)/etc/profile.d/conda.sh && "
        f"conda activate {quoted_env} && "
        f"taxmyphage run --no-figures -i {quoted_input} -t {threads}"
    )
    return command


def main():
    """Validate inputs and invoke the external TaxMyPhage command."""
    args = parse_args()

    if args.verbose:
        ic.enable()
    else:
        ic.disable()

    input_path = Path(args.input)

    if not input_path.is_file():
        die(f"Input FASTA file not found: {input_path}")

    if args.threads < 1:
        die("--threads must be at least 1")

    command = build_command(str(input_path), args.env, args.threads)

    ic("Input FASTA", str(input_path))
    ic("Conda environment", args.env)
    ic("Threads", args.threads)
    ic("Command", command)

    print("Command to run:")
    print(command)

    if args.dry_run:
        print("Dry-run enabled, command not executed.")
        return

    try:
        result = subprocess.run(
            ["bash", "-lc", command],
            check=False,
            text=True,
        )
    except Exception as e:
        die(f"Failed to execute command: {e}")

    ic("Return code", result.returncode)

    if result.returncode != 0:
        die(f"TaxMyPhage command failed with exit code {result.returncode}")

    print("TaxMyPhage completed successfully.")


if __name__ == "__main__":
    main()
