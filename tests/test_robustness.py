"""Shape and finiteness of the stability suite on a reduced residue set.

The reported stability values need 19 full refits and are out of reach of a test
run. This exercises the same code path on three residues and checks only that it
returns a usable result.
"""
from __future__ import annotations

import math

import pytest

from ZF import robustness, view_b
from ZF.graphs import load_graph_cache

SUBSET = ["ALA", "GLY", "SER"]


@pytest.mark.slow
def test_coordinate_for_subset_returns_a_finite_coordinate(data_dir):
    graphs = load_graph_cache(data_dir / "view_b/graphs")
    zf = robustness.coordinate_for_subset(
        data_dir, graphs, SUBSET, seed=view_b.PRODUCTION_SEED
    )
    assert zf is not None
    assert list(zf.index) == SUBSET
    assert all(math.isfinite(v) for v in zf.to_numpy())
