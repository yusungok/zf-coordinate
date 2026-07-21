"""Atomic graph construction from XYZ geometries.

Each molecule becomes a graph whose nodes carry atomic numbers and centred
Cartesian coordinates, with edges between every pair of atoms within a distance
cutoff.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

EDGE_CUTOFF_ANGSTROM = 5.5

PERIODIC = {
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Ne": 10,
    "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18, "K": 19,
    "Ca": 20, "Fe": 26, "Cu": 29, "Zn": 30, "Se": 34, "Br": 35, "I": 53,
}


def read_xyz(path):
    """Read atomic numbers and coordinates from an XYZ file.

    Parameters
    ----------
    path : path-like

    Returns
    -------
    (ndarray of shape (n_atoms,), ndarray of shape (n_atoms, 3))
        Atomic numbers and coordinates in Angstrom.
    """
    path = Path(path)
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    try:
        n_atoms = int(lines[0].strip())
    except (ValueError, IndexError) as exc:
        raise ValueError(f"invalid XYZ header in {path}") from exc

    numbers, coords = [], []
    for line in lines[2 : 2 + n_atoms]:
        symbol, x, y, z = line.split()[:4]
        atomic_number = PERIODIC.get(symbol) or PERIODIC.get(symbol.capitalize())
        if atomic_number is None:
            raise ValueError(f"unknown element symbol {symbol!r} in {path}")
        numbers.append(atomic_number)
        coords.append([float(x), float(y), float(z)])

    return np.array(numbers, dtype=np.int64), np.array(coords, dtype=np.float32)


def center_positions(pos):
    """Translate coordinates so their centroid is at the origin.

    Returns
    -------
    ndarray of shape (n_atoms, 3)
    """
    return pos - pos.mean(axis=0, keepdims=True)


def build_edges(pos, cutoff=EDGE_CUTOFF_ANGSTROM):
    """Build the directed edge list for all atom pairs within cutoff.

    Parameters
    ----------
    pos : ndarray of shape (n_atoms, 3)
        Coordinates in Angstrom.
    cutoff : float
        Distance cutoff in Angstrom.

    Returns
    -------
    ndarray of shape (2, n_edges)
    """
    n = pos.shape[0]
    if n < 2:
        return np.empty((2, 0), dtype=np.int64)
    d2 = ((pos[:, None, :] - pos[None, :, :]) ** 2).sum(-1)
    src, dst = np.where((d2 > 0) & (d2 <= cutoff * cutoff))
    return np.stack([src, dst], axis=0).astype(np.int64)


def build_graph_cache(geometry_dir, out_dir):
    """Write one compressed graph file per geometry.

    Parameters
    ----------
    geometry_dir : path-like
        Directory of .xyz files.
    out_dir : path-like
        Destination for .npz graph files.

    Returns
    -------
    list of str
        Molecule names written, sorted.
    """
    geometry_dir, out_dir = Path(geometry_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    names = []
    for xyz in sorted(geometry_dir.glob("*.xyz")):
        z, pos = read_xyz(xyz)
        pos = center_positions(pos)
        np.savez_compressed(
            out_dir / f"{xyz.stem}.npz", z=z, pos=pos, edge_index=build_edges(pos)
        )
        names.append(xyz.stem)
    return names


def load_graph_cache(graph_dir):
    """Load cached graphs as torch tensors, keyed by upper-case molecule name.

    Parameters
    ----------
    graph_dir : path-like

    Returns
    -------
    dict of {str: (Tensor, Tensor, Tensor)}
        Atomic numbers, coordinates, and edge index per molecule.
    """
    # Imported here, not at module scope, so the base install runs without torch.
    import torch

    graphs = {}
    for path in sorted(Path(graph_dir).glob("*.npz")):
        d = np.load(path)
        graphs[path.stem.upper()] = (
            torch.from_numpy(d["z"].astype(np.int64)),
            torch.from_numpy(d["pos"].astype(np.float32)),
            torch.from_numpy(d["edge_index"].astype(np.int64)),
        )
    return graphs
