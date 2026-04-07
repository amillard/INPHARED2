#!/usr/bin/env python3
"""CheckV stage entrypoint placeholder for future package migration."""

from __future__ import annotations

def main(argv: list[str] | None = None) -> int:
    """Explain that the packaged CheckV entrypoint has not been migrated yet."""
    raise NotImplementedError(
        "The packaged CheckV entrypoint has not been migrated yet. "
        "Use scripts/inphared_run_checkv.py for now."
    )


if __name__ == "__main__":
    raise SystemExit(main())
