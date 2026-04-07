"""Allow `python -m inphared` to behave like the installed CLI command."""

from inphared.cli import main


if __name__ == "__main__":
    raise SystemExit(main())
