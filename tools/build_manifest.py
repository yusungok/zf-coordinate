#!/usr/bin/env python3
"""Write a SHA-256 manifest of every file under data/."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
MANIFEST = DATA / "MANIFEST.sha256.json"

# Filesystem browsers drop these into any directory the user opens.
IGNORED_NAMES = {".DS_Store", "Thumbs.db", "desktop.ini", ".directory"}


def sha256(path):
    """Hash a file in 1 MiB blocks.

    Returns
    -------
    str
        Hex digest.
    """
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    """Regenerate the manifest.

    Returns
    -------
    int
        Process exit status.
    """
    entries = {}
    for path in sorted(DATA.rglob("*")):
        if not path.is_file() or path == MANIFEST or path.name in IGNORED_NAMES:
            continue
        entries[path.relative_to(DATA).as_posix()] = {
            "sha256": sha256(path),
            "bytes": path.stat().st_size,
        }
    MANIFEST.write_text(
        json.dumps({"n_files": len(entries), "files": entries}, indent=2),
        encoding="utf-8",
        newline="\n",
    )
    total = sum(e["bytes"] for e in entries.values())
    print(f"{len(entries)} files, {total / 1e6:.1f} MB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
