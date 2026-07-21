"""The cube-to-descriptor path, end to end, on the one residue whose cubes ship.

The other eighteen residues cannot exercise this path without the full cube set.
Alanine covers it: cube to surface points to descriptors, each step compared
against what is shipped.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from ZF import cubes, patch, surface

RESIDUE = "Ala"
TOLERANCE = 1e-4


@pytest.fixture(scope="module")
def extracted(example_dir):
    density = cubes.read_cube(example_dir / f"{RESIDUE}_dens.cube.gz")
    potential = cubes.read_cube(example_dir / f"{RESIDUE}_esp.cube.gz")
    return cubes.isodensity_surface(density, potential)


def test_point_count_matches_shipped_surface(data_dir, extracted):
    points, _ = extracted
    shipped, _ = surface.load_surface_points(data_dir, RESIDUE)
    assert len(points) == len(shipped)


def test_extracted_surface_matches_shipped_surface(data_dir, extracted):
    points, potential = extracted
    shipped_points, shipped_potential = surface.load_surface_points(data_dir, RESIDUE)
    assert np.allclose(points, shipped_points, atol=1e-5)
    assert np.allclose(potential, shipped_potential, atol=1e-6)


def test_descriptors_from_cubes_match_shipped_table(data_dir, extracted):
    points, potential = extracted
    computed = patch.summarize_points(points * cubes.BOHR_TO_ANGSTROM, potential)
    shipped = (
        pd.read_csv(data_dir / "descriptors/surface_patch.csv")
        .set_index("residue")
        .loc[RESIDUE]
    )
    for column in patch.DESCRIPTOR_COLUMNS:
        assert computed[column] == pytest.approx(float(shipped[column]), abs=TOLERANCE)


def test_center_of_nuclear_charge_lies_inside_the_molecule(example_dir):
    density = cubes.read_cube(example_dir / f"{RESIDUE}_dens.cube.gz")
    centre = cubes.center_of_nuclear_charge(density)
    nuclei = density["nuclei"]
    assert np.all(centre >= nuclei.min(axis=0))
    assert np.all(centre <= nuclei.max(axis=0))
