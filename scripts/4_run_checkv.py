#!/usr/bin/env python3
"""Legacy helper to run CheckV end_to_end on a combined FASTA file."""

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path

from icecream import ic


def parse_args():
    """Parse CLI arguments for the legacy CheckV launcher."""
    parser = argparse.ArgumentParser(
        description="Run CheckV end_to_end on a FASTA file using a specified conda environment."
    )
    parser.add_argument(
        "-i",
        "--input",
        default="new_Genomes.fasta",
        help="Input FASTA file (default: new_Genomes.fasta)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="checkv",
        help="Output directory for CheckV (default: checkv)",
    )
    parser.add_argument(
        "-d",
        "--database",
        default="~/shared/checkv-db-v1.6/",
        help="Path to CheckV database (default: ~/shared/checkv-db-v1.6/)",
    )
    parser.add_argument(
        "-e",
        "--env",
        default="checkv",
        help="Conda environment name to use (default: checkv)",
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=12,
        help="Number of threads to use (default: 12)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Run even if the output directory already exists.",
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


def build_command(input_fasta: str, output_dir: str, database_dir: str, env_name: str, threads: int) -> str:
    """Build the shell command used to activate the environment and run CheckV."""
    quoted_input = shlex.quote(input_fasta)
    quoted_output = shlex.quote(output_dir)
    quoted_database = shlex.quote(database_dir)
    quoted_env = shlex.quote(env_name)

    command = (
        "source $(conda info --base)/etc/profile.d/conda.sh && "
        f"conda activate {quoted_env} && "
        f"checkv end_to_end -d {quoted_database} {quoted_input} {quoted_output} -t {threads}"
    )
    return command


def main():
    """Validate inputs and invoke the external CheckV command."""
    args = parse_args()

    if args.verbose:
        ic.enable()
    else:
        ic.disable()

    input_path = Path(args.input)
    output_dir = Path(args.output)
    database_dir = Path(os.path.expanduser(args.database))

    if not input_path.is_file():
        die(f"Input FASTA file not found: {input_path}")

    if not database_dir.is_dir():
        die(f"CheckV database directory not found: {database_dir}")

    if args.threads < 1:
        die("--threads must be at least 1")

    ic("Input FASTA", str(input_path))
    ic("Output directory", str(output_dir))
    ic("Database directory", str(database_dir))
    ic("Conda environment", args.env)
    ic("Threads", args.threads)

    if output_dir.exists() and not args.force:
        print(f"Output directory already exists, skipping run: {output_dir}")
        return

    command = build_command(
        input_fasta=str(input_path),
        output_dir=str(output_dir),
        database_dir=str(database_dir),
        env_name=args.env,
        threads=args.threads,
    )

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
        die(f"CheckV command failed with exit code {result.returncode}")

    print("CheckV completed successfully.")


if __name__ == "__main__":
    main()
