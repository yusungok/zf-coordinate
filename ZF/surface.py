"""Surface descriptors from sampled surface points.

Two descriptor families are computed on the same isodensity surface: patch
descriptors, which segment the potential and measure how unevenly it is
distributed, and the statistical descriptors of Politzer and co-workers, which
summarize the potential's range, variance, and balance.

For charged species the net-charge monopole is removed about the centre of
nuclear charge before either family is computed.

The two families are reported in different units, following the convention of
their respective literatures: patch descriptors in atomic units (hartree per
elementary charge) and the statistical descriptors in kcal/mol.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ZF import cubes, patch

RESIDUES = [
    "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "Ile", "Leu",
    "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val",
]

ATOMIC_NUMBER = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "P": 15}

HARTREE_TO_KCAL_PER_MOL = 627.5094740631


def load_surface_points(data_dir, residue):
    """Load the shipped surface sample points for one residue.

    Parameters
    ----------
    data_dir : path-like
    residue : str
        Mixed-case three-letter name, e.g. 'Ala'.

    Returns
    -------
    (ndarray of shape (n_points, 3), ndarray of shape (n_points,))
        Points in Bohr and raw potential in atomic units.
    """
    df = pd.read_csv(Path(data_dir) / f"surface/{residue}.csv.gz")
    return df[["x_bohr", "y_bohr", "z_bohr"]].to_numpy(), df["V_au"].to_numpy()


def charges(data_dir):
    """Net molecular charge per residue.

    Returns
    -------
    dict of {str: int}
    """
    df = pd.read_csv(Path(data_dir) / "descriptors/surface_esp_branch_a.csv")
    return {r: int(q) for r, q in zip(df["residue"], df["charge"])}


def nuclear_charge_centre(data_dir, residue):
    """Charge-weighted nuclear centroid from the shipped geometry, in Bohr.

    Parameters
    ----------
    data_dir : path-like
    residue : str

    Returns
    -------
    ndarray of shape (3,)
    """
    lines = (Path(data_dir) / f"geometries/{residue}.xyz").read_text().splitlines()
    n = int(lines[0].split()[0])
    symbols = [ln.split()[0] for ln in lines[2 : 2 + n]]
    coords = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2 : 2 + n]])
    coords = coords / cubes.BOHR_TO_ANGSTROM
    z = np.array([ATOMIC_NUMBER[s] for s in symbols], float)
    return (coords * z[:, None]).sum(axis=0) / z.sum()


def politzer_statistics(potential_au):
    """Statistical descriptors of the surface electrostatic potential.

    Parameters
    ----------
    potential_au : ndarray of shape (n_points,)
        Potential in atomic units.

    Returns
    -------
    dict
        Extremes and means in kcal/mol, the positive, negative, and total
        variances in (kcal/mol)^2, the dimensionless balance parameter nu, and
        the internal charge separation Pi in kcal/mol.
    """
    potential = np.asarray(potential_au, float) * HARTREE_TO_KCAL_PER_MOL
    pos = potential[potential > 0]
    neg = potential[potential < 0]
    mean = float(potential.mean())
    sigma2_pos = float(((pos - pos.mean()) ** 2).mean()) if len(pos) else 0.0
    sigma2_neg = float(((neg - neg.mean()) ** 2).mean()) if len(neg) else 0.0
    sigma2_tot = sigma2_pos + sigma2_neg
    return {
        "Vmin": float(potential.min()),
        "Vmax": float(potential.max()),
        "Vmean": mean,
        "Vpos_mean": float(pos.mean()) if len(pos) else 0.0,
        "Vneg_mean": float(neg.mean()) if len(neg) else 0.0,
        "sigma2_pos": sigma2_pos,
        "sigma2_neg": sigma2_neg,
        "sigma2_tot": sigma2_tot,
        "nu": float(sigma2_pos * sigma2_neg / sigma2_tot**2) if sigma2_tot > 0 else 0.0,
        "Pi": float(np.abs(potential - mean).mean()),
    }


def descriptors_for(data_dir, residue):
    """Patch descriptors for one residue from the shipped surface points.

    Parameters
    ----------
    data_dir : path-like
    residue : str

    Returns
    -------
    dict
        Patch descriptor summary plus n_surface_points.
    """
    data_dir = Path(data_dir)
    points, potential = load_surface_points(data_dir, residue)
    charge = charges(data_dir).get(residue, 0)
    if charge != 0:
        potential = cubes.remove_monopole(
            points, potential, charge, nuclear_charge_centre(data_dir, residue)
        )
    summary = patch.summarize_points(points * cubes.BOHR_TO_ANGSTROM, potential)
    summary["n_surface_points"] = len(points)
    return summary


def build_patch_table(data_dir, residues=None):
    """Regenerate the patch descriptor table for all residues.

    Parameters
    ----------
    data_dir : path-like
    residues : sequence of str, optional
        Defaults to the 19 residues of the study.

    Returns
    -------
    DataFrame
        One row per residue, columns as in data/descriptors/surface_patch.csv.
    """
    residues = residues or RESIDUES
    rows = []
    for residue in residues:
        summary = descriptors_for(data_dir, residue)
        summary["residue"] = residue
        summary["isovalue"] = cubes.ISOVALUE
        rows.append(summary)
    columns = ["residue", "isovalue"] + patch.DESCRIPTOR_COLUMNS + ["n_surface_points"]
    return pd.DataFrame(rows)[columns]
