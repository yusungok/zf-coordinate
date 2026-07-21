"""View A: surface electrostatics and molecular shape.

Twenty-seven descriptors per residue, in four blocks:

- ten statistical descriptors of the surface electrostatic potential
- eight patch descriptors of the same surface
- five size-intensive shape ratios from the optimized geometry
- four solvent-accessible surface sampling counts

All five shape ratios are intensive. The four sampling counts are extensive and
are the only size-carrying columns in the block.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ZF import sasa, surface

POLITZER_COLUMNS = [
    "Vmin", "Vmax", "Vmean", "Vpos_mean", "Vneg_mean",
    "sigma2_pos", "sigma2_neg", "sigma2_tot", "Pi", "nu",
]

PATCH_COLUMNS = [
    "mep_patch_count_pos", "mep_patch_count_neg", "mep_patch_area_gini",
    "mep_patch_contrast", "mep_sigma", "mep_bipolarity",
    "mep_patch_hetero_index", "mep_coverage",
]

RESIDUE_KEY = {r: r.upper() for r in surface.RESIDUES}


def shape_ratios(xyz_path, charge):
    """Size-intensive three-dimensional shape descriptors.

    Bond perception is required, so the net charge must be supplied.

    Parameters
    ----------
    xyz_path : path-like
    charge : int
        Net molecular charge.

    Returns
    -------
    dict
        Asphericity, eccentricity, the two normalized principal moment ratios,
        and the spherocity index. All dimensionless.
    """
    # Imported here, not at module scope, so the base install runs without rdkit.
    from rdkit import Chem
    from rdkit.Chem import Descriptors3D, rdDetermineBonds

    mol = Chem.MolFromXYZFile(str(xyz_path))
    rdDetermineBonds.DetermineBonds(mol, charge=int(charge))
    return {
        "A_rd3d_Asphericity": Descriptors3D.Asphericity(mol),
        "A_rd3d_Eccentricity": Descriptors3D.Eccentricity(mol),
        "A_rd3d_NPR1": Descriptors3D.NPR1(mol),
        "A_rd3d_NPR2": Descriptors3D.NPR2(mol),
        "A_rd3d_SpherocityIdx": Descriptors3D.SpherocityIndex(mol),
    }


def read_geometry(path):
    """Read element symbols and coordinates from an XYZ file.

    Returns
    -------
    (list of str, ndarray of shape (n_atoms, 3))
        Symbols and coordinates in Angstrom.
    """
    lines = Path(path).read_text().splitlines()
    n = int(lines[0].split()[0])
    symbols = [ln.split()[0] for ln in lines[2 : 2 + n]]
    coords = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2 : 2 + n]])
    return symbols, coords


def build(data_dir, residues=None):
    """Assemble the View A descriptor table from shipped surface points and geometries.

    Parameters
    ----------
    data_dir : path-like
    residues : sequence of str, optional
        Mixed-case names; defaults to the 19 residues of the study.

    Returns
    -------
    DataFrame
        Indexed by aa_key, 27 columns prefixed A_.
    """
    data_dir = Path(data_dir)
    residues = residues or surface.RESIDUES
    charges = surface.charges(data_dir)
    esp = pd.read_csv(data_dir / "descriptors/surface_esp_branch_c.csv").set_index("residue")

    rows = []
    for residue in residues:
        record = {"aa_key": RESIDUE_KEY[residue]}
        for column in POLITZER_COLUMNS:
            record[f"A_pol_{column}"] = float(esp.loc[residue, column])

        patch_summary = surface.descriptors_for(data_dir, residue)
        for column in PATCH_COLUMNS:
            record[f"A_{column}"] = float(patch_summary[column])

        geometry = data_dir / f"geometries/{residue}.xyz"
        record.update(shape_ratios(geometry, charges.get(residue, 0)))
        symbols, coords = read_geometry(geometry)
        record.update(sasa.surface_point_counts(symbols, coords))
        rows.append(record)

    return pd.DataFrame(rows).set_index("aa_key")
