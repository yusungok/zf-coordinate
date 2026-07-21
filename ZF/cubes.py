"""Isodensity surface extraction from density and potential cube files.

The surface is the rho = 0.001 atomic-unit isodensity contour, located by linear
interpolation between adjacent grid points along each axis. The electrostatic
potential is interpolated to the same locations. Points lying within a scaled
covalent radius of any nucleus are discarded, which removes spurious crossings
inside the atomic cores.
"""
from __future__ import annotations

import gzip
import os
from pathlib import Path

import numpy as np

BOHR_TO_ANGSTROM = 0.52917721067
ISOVALUE = 0.001

COVALENT_RADIUS = {1: 0.59, 6: 1.44, 7: 1.34, 8: 1.25, 15: 1.80, 16: 1.98}
DEFAULT_COVALENT_RADIUS = 1.5
EXCLUSION_FACTOR = 1.3


def read_cube(path):
    """Read a Gaussian cube file, transparently handling gzip.

    Parameters
    ----------
    path : path-like
        Path to a .cube or .cube.gz file; a bare .cube path also matches an
        adjacent .cube.gz.

    Returns
    -------
    dict
        Keys origin, shape, steps, atomic_numbers, nuclei, data. Lengths are in
        Bohr; data has shape given by shape.
    """
    path = Path(path)
    if path.suffix == ".gz" or not path.exists():
        gz = path if path.suffix == ".gz" else Path(str(path) + ".gz")
        if not gz.exists():
            raise FileNotFoundError(f"no cube file at {path} or {gz}")
        raw = gzip.open(gz, "rt").read().splitlines()
    else:
        raw = path.read_text().splitlines()

    n_atoms = int(raw[2].split()[0])
    count = abs(n_atoms)
    origin = np.array([float(v) for v in raw[2].split()[1:4]])
    shape = [int(raw[3 + i].split()[0]) for i in range(3)]
    steps = np.array([[float(v) for v in raw[3 + i].split()[1:4]] for i in range(3)])
    atomic_numbers = np.array([int(raw[6 + i].split()[0]) for i in range(count)])
    nuclei = np.array([[float(v) for v in raw[6 + i].split()[2:5]] for i in range(count)])

    values = []
    for line in raw[6 + count :]:
        values.extend(float(v) for v in line.split())
    data = np.array(values[: shape[0] * shape[1] * shape[2]]).reshape(*shape)

    return {
        "origin": origin,
        "shape": shape,
        "steps": steps,
        "atomic_numbers": atomic_numbers,
        "nuclei": nuclei,
        "data": data,
    }


def isodensity_surface(density, potential, isovalue=ISOVALUE):
    """Locate the isodensity surface and interpolate the potential onto it.

    Parameters
    ----------
    density, potential : dict
        Cube dictionaries from read_cube, sharing a grid.
    isovalue : float
        Density contour in atomic units.

    Returns
    -------
    (ndarray of shape (n_points, 3), ndarray of shape (n_points,))
        Surface points in Bohr and the potential in atomic units.
    """
    rho, V = density["data"], potential["data"]
    origin, steps = density["origin"], density["steps"]
    nuclei = density["nuclei"]
    exclusion2 = np.array(
        [
            (COVALENT_RADIUS.get(int(z), DEFAULT_COVALENT_RADIUS) * EXCLUSION_FACTOR) ** 2
            for z in density["atomic_numbers"]
        ]
    )

    points, potentials = [], []
    for axis in range(3):
        r0 = np.take(rho, range(0, rho.shape[axis] - 1), axis=axis)
        r1 = np.take(rho, range(1, rho.shape[axis]), axis=axis)
        v0 = np.take(V, range(0, V.shape[axis] - 1), axis=axis)
        v1 = np.take(V, range(1, V.shape[axis]), axis=axis)

        crossing = (r0 - isovalue) * (r1 - isovalue) < 0
        denominator = r1 - r0
        t = np.where(
            crossing & (denominator != 0),
            (isovalue - r0) / np.where(denominator == 0, 1, denominator),
            np.nan,
        )

        for idx in np.array(np.where(crossing & np.isfinite(t))).T:
            i, j, k = idx
            frac = t[i, j, k]
            p = origin + idx[0] * steps[0] + idx[1] * steps[1] + idx[2] * steps[2] + frac * steps[axis]
            if np.any(((nuclei - p) ** 2).sum(axis=1) < exclusion2):
                continue
            points.append(p)
            potentials.append(v0[i, j, k] + frac * (v1[i, j, k] - v0[i, j, k]))

    return np.array(points), np.array(potentials)


def center_of_nuclear_charge(density):
    """Charge-weighted centroid of the nuclei, in Bohr.

    Parameters
    ----------
    density : dict
        Cube dictionary from read_cube.

    Returns
    -------
    ndarray of shape (3,)
    """
    z = density["atomic_numbers"]
    return (density["nuclei"] * z[:, None]).sum(axis=0) / z.sum()


def remove_monopole(points, potential, charge, origin):
    """Subtract the point-charge potential of a net molecular charge.

    For an ion, the surface potential is dominated by the net charge; removing
    the monopole term leaves the anisotropy that distinguishes one ion from
    another. Neutral species are returned unchanged.

    Parameters
    ----------
    points : ndarray of shape (n_points, 3)
        Surface points in Bohr.
    potential : ndarray of shape (n_points,)
        Potential in atomic units.
    charge : int
        Net molecular charge in units of the elementary charge.
    origin : ndarray of shape (3,)
        Expansion centre in Bohr.

    Returns
    -------
    ndarray of shape (n_points,)
    """
    if charge == 0:
        return potential
    distance = np.linalg.norm(points - origin[None, :], axis=1)
    return potential - charge / np.where(distance < 1e-6, 1e-6, distance)
