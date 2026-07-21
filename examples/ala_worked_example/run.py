#!/usr/bin/env python3
"""Cube to descriptor, end to end, for alanine.

Extracts the isodensity surface from the shipped density and potential cubes,
compares it to the sampled surface points in data/surface, computes the patch
and potential-statistics descriptors from it, and compares those to the shipped
descriptor tables.

Alanine is the only residue whose cubes are included in the package; see the
README for how to obtain the rest.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ZF import cubes, patch, surface

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "data"
RESIDUE = "Ala"


def main():
    """Run the comparison and print a table of deviations.

    Returns
    -------
    int
        Process exit status; non-zero if any deviation exceeds tolerance.
    """
    density = cubes.read_cube(HERE / f"{RESIDUE}_dens.cube.gz")
    potential = cubes.read_cube(HERE / f"{RESIDUE}_esp.cube.gz")
    points, values = cubes.isodensity_surface(density, potential)

    shipped_points, shipped_values = surface.load_surface_points(DATA, RESIDUE)
    print(f"surface points extracted from cubes: {len(points)}")
    print(f"surface points shipped in data/surface: {len(shipped_points)}")
    print(f"max coordinate deviation: {np.abs(points - shipped_points).max():.2e} Bohr")
    print(f"max potential deviation:  {np.abs(values - shipped_values).max():.2e} a.u.")

    computed = patch.summarize_points(points * cubes.BOHR_TO_ANGSTROM, values)
    shipped = (
        pd.read_csv(DATA / "descriptors/surface_patch.csv").set_index("residue").loc[RESIDUE]
    )

    print(f"\n{'descriptor':<26}{'from cubes':>14}{'shipped':>14}{'deviation':>13}")
    worst = 0.0
    for column in patch.DESCRIPTOR_COLUMNS:
        got, want = float(computed[column]), float(shipped[column])
        worst = max(worst, abs(got - want))
        print(f"{column:<26}{got:>14.6f}{want:>14.6f}{abs(got - want):>13.2e}")

    stats = surface.politzer_statistics(values)
    esp = (
        pd.read_csv(DATA / "descriptors/surface_esp_branch_c.csv")
        .set_index("residue")
        .loc[RESIDUE]
    )
    print(f"\n{'statistic':<26}{'from cubes':>14}{'shipped':>14}{'deviation':>13}")
    for column in ["Vmin", "Vmax", "Vmean", "sigma2_tot", "nu", "Pi"]:
        got, want = float(stats[column]), float(esp[column])
        print(f"{column:<26}{got:>14.6f}{want:>14.6f}{abs(got - want):>13.2e}")

    print(f"\nlargest patch descriptor deviation: {worst:.2e}")
    return 0 if worst < 1e-4 else 1


if __name__ == "__main__":
    raise SystemExit(main())
