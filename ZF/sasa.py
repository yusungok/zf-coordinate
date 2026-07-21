"""Solvent-accessible surface sampling.

Shrake-Rupley sampling: each atom is surrounded by a Fibonacci lattice of points
at its van der Waals radius plus the probe radius, and points falling inside any
other atom's expanded sphere are discarded.

The returned quantities are counts of surviving sample points, split by the
polarity of the atom that generated them. At fixed sampling density a count is
proportional to accessible area, but it is not an area in squared Angstrom.
"""
from __future__ import annotations

import math

import numpy as np

VDW_RADIUS = {1: 1.20, 6: 1.70, 7: 1.55, 8: 1.52, 9: 1.47, 15: 1.80, 16: 1.80, 17: 1.75}
DEFAULT_RADIUS = 1.70
PROBE_RADIUS = 1.4
SAMPLES_PER_ATOM = 512

ATOMIC_NUMBER = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16, "Cl": 17}
# The split is by complement of APOLAR_ELEMENTS: anything outside it counts as polar.
# POLAR_ELEMENTS names the elements that branch is meant to catch.
POLAR_ELEMENTS = {"O", "N", "S", "P"}
APOLAR_ELEMENTS = {"C", "H", "F", "Cl", "Br", "I"}


def fibonacci_sphere(n):
    """Generate n approximately equidistributed points on the unit sphere.

    Parameters
    ----------
    n : int

    Returns
    -------
    ndarray of shape (n, 3)
    """
    points = np.zeros((n, 3), float)
    golden = (1 + 5**0.5) / 2
    for k in range(n):
        z = 1 - 2 * (k + 0.5) / n
        r = math.sqrt(max(0.0, 1 - z * z))
        phi = 2 * math.pi * (k / golden)
        points[k] = [r * math.cos(phi), r * math.sin(phi), z]
    return points


def sample_surface_points(symbols, coords, probe=PROBE_RADIUS, samples=SAMPLES_PER_ATOM):
    """Sample accessible surface points for each atom.

    Parameters
    ----------
    symbols : sequence of str
        Element symbols.
    coords : ndarray of shape (n_atoms, 3)
        Coordinates in Angstrom.
    probe : float
        Probe radius in Angstrom.
    samples : int
        Sample points per atom before occlusion.

    Returns
    -------
    (ndarray of shape (n_points, 3), ndarray of shape (n_points,))
        Surviving points and the index of the atom that generated each.
    """
    radii = np.array(
        [VDW_RADIUS.get(ATOMIC_NUMBER.get(s, 6), DEFAULT_RADIUS) for s in symbols], float
    )
    sphere = fibonacci_sphere(samples)
    points, owners = [], []
    for i in range(len(symbols)):
        candidates = coords[i] + (radii[i] + probe) * sphere
        keep = np.ones(samples, dtype=bool)
        for j in range(len(symbols)):
            if j == i:
                continue
            keep &= ((candidates - coords[j]) ** 2).sum(axis=1) >= (radii[j] + probe) ** 2
        points.append(candidates[keep])
        owners.append(np.full(int(keep.sum()), i))
    return np.vstack(points), np.concatenate(owners)


def surface_point_counts(symbols, coords, probe=PROBE_RADIUS, samples=SAMPLES_PER_ATOM):
    """Count accessible surface sample points, split by atom polarity.

    Atoms whose element is in neither polarity set are counted as polar.

    Parameters
    ----------
    symbols : sequence of str
    coords : ndarray of shape (n_atoms, 3)
        Coordinates in Angstrom.
    probe : float
    samples : int

    Returns
    -------
    dict
        Keys A_sasa_apolar, A_sasa_polar, A_sasa_total, A_sasa_apolar_ratio.
        All counts are numbers of sample points.
    """
    _, owners = sample_surface_points(symbols, coords, probe=probe, samples=samples)
    apolar = polar = 0
    for i, symbol in enumerate(symbols):
        n = int((owners == i).sum())
        if symbol in APOLAR_ELEMENTS:
            apolar += n
        else:
            polar += n
    total = apolar + polar
    return {
        "A_sasa_apolar": float(apolar),
        "A_sasa_polar": float(polar),
        "A_sasa_total": float(total),
        "A_sasa_apolar_ratio": float(apolar / total if total else 0.0),
    }
