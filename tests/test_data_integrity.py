"""Integrity check on the shipped data files.

Each file is compared against data/MANIFEST.sha256.json, confirming a checkout
holds the released bytes. This is an integrity check, not a reproduction check;
reproduction is tested in test_coordinate.py, test_surface.py, and
test_observables.py.
"""
from __future__ import annotations

import hashlib
import json

import pytest

# Filesystem browsers drop these into any directory the user opens. They are not
# package content, so they are not enumerated; the hash check below is unaffected.
IGNORED_NAMES = {".DS_Store", "Thumbs.db", "desktop.ini", ".directory"}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


@pytest.fixture(scope="module")
def manifest(data_dir):
    return json.loads((data_dir / "MANIFEST.sha256.json").read_text(encoding="utf-8"))


def test_manifest_covers_every_data_file(data_dir, manifest):
    on_disk = {
        p.relative_to(data_dir).as_posix()
        for p in data_dir.rglob("*")
        if p.is_file() and p.name != "MANIFEST.sha256.json" and p.name not in IGNORED_NAMES
    }
    assert on_disk == set(manifest["files"])


def test_every_file_matches_its_recorded_hash(data_dir, manifest):
    mismatched = [
        name
        for name, entry in manifest["files"].items()
        if sha256(data_dir / name) != entry["sha256"]
    ]
    assert not mismatched, f"altered files: {mismatched}"


def test_recorded_sizes_match(data_dir, manifest):
    wrong = [
        name
        for name, entry in manifest["files"].items()
        if (data_dir / name).stat().st_size != entry["bytes"]
    ]
    assert not wrong, f"size mismatch: {wrong}"
