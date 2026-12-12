#!/usr/bin/env python3
"""Rebuild the committed gallery artifacts (used by CI determinism checks)."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rct_rand.demo import build_gallery  # noqa: E402


def main() -> int:
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "gallery"
    build_gallery(out_dir)
    print(f"gallery written to {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
