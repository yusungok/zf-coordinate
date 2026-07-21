"""Surface descriptors regenerated from the shipped sample points match the tables.

Both descriptor families are regenerated from data/surface, which is the compact
form of the electrostatic branch. Tolerances reflect the six-decimal rounding of
the shipped point coordinates and the four-decimal rounding of the tables.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from ZF import cubes, patch, surface

TOLERANCE_PATCH = 1e-4
TOLERANCE_STATISTICS_RELATIVE = 1e-3

SAMPLE_RESIDUES = surface.RESIDUES


@pytest.fixture(scope="module")
def shipped_patch(data_dir):
    return pd.read_csv(data_dir / "descriptors/surface_patch.csv").set_index("residue")


@pytest.fixture(scope="module")
def shipped_statistics(data_dir):
    return pd.read_csv(data_dir / "descriptors/surface_esp_branch_c.csv").set_index("residue")


@pytest.mark.parametrize("residue", SAMPLE_RESIDUES)
def test_patch_descriptors_reproduce(data_dir, shipped_patch, residue):
    computed = surface.descriptors_for(data_dir, residue)
    for column in patch.DESCRIPTOR_COLUMNS:
        assert computed[column] == pytest.approx(
            float(shipped_patch.loc[residue, column]), abs=TOLERANCE_PATCH
        )


@pytest.mark.parametrize("residue", SAMPLE_RESIDUES)
def test_potential_statistics_reproduce(data_dir, shipped_statistics, residue):
    points, potential = surface.load_surface_points(data_dir, residue)
    charge = surface.charges(data_dir).get(residue, 0)
    if charge != 0:
        potential = cubes.remove_monopole(
            points, potential, charge, surface.nuclear_charge_centre(data_dir, residue)
        )
    computed = surface.politzer_statistics(potential)
    for column in ["Vmin", "Vmax", "Vmean", "sigma2_tot", "nu", "Pi"]:
        expected = float(shipped_statistics.loc[residue, column])
        assert computed[column] == pytest.approx(
            expected, rel=TOLERANCE_STATISTICS_RELATIVE, abs=1e-6
        )


def test_monopole_removal_is_identity_for_neutrals():
    points = np.random.default_rng(0).normal(size=(50, 3)) * 5
    potential = np.random.default_rng(1).normal(size=50)
    assert np.array_equal(cubes.remove_monopole(points, potential, 0, np.zeros(3)), potential)


def test_gini_bounds():
    assert patch.gini([1.0, 1.0, 1.0]) == pytest.approx(0.0, abs=1e-12)
    assert 0.0 < patch.gini([1.0, 1.0, 100.0]) < 1.0


def test_surface_point_counts_are_counts(data_dir):
    from ZF import sasa, view_a

    symbols, coords = view_a.read_geometry(data_dir / "geometries/Gly.xyz")
    counts = sasa.surface_point_counts(symbols, coords)
    assert counts["A_sasa_total"] == counts["A_sasa_polar"] + counts["A_sasa_apolar"]
    assert float(counts["A_sasa_total"]).is_integer()
    assert 0.0 <= counts["A_sasa_apolar_ratio"] <= 1.0
