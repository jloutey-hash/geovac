"""Repo-hygiene sweep (2026-11-28): fifth run of the 2026-06-10 sweep.

Same rules as archive_sweep_2026_11_20.py, imported rather than copied: keep what is pinned, referenced
(by bare name or as `debug/<name>` anywhere in CLAUDE.md, README.md, docs/, tests/, geovac/, papers/,
.claude/ or debug/qa/), recent, or imported by something kept; move the rest to debug/archive/<arc>/.
Only the cutoff, the pin set and the manifest tag differ.  Nothing is deleted.
Manifest (old -> new): debug/archive/sweep_manifest_2026_11_28.json.
Run with --dry-run to print counts without moving anything.
"""
from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_sweep_2026_11_20 as fourth  # noqa: E402

fourth.CUTOFF = datetime(2026, 11, 24)
fourth.TAG = "2026_11_28"
fourth.PINNED = fourth.PINNED | {"archive_sweep_2026_11_28.py"}

if __name__ == "__main__":
    sys.exit(fourth.main("--dry-run" in sys.argv))
