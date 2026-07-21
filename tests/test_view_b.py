"""The geometric encoder, its checkpoint, and the tolerance under retraining.

Loading and evaluating the shipped checkpoint involves no randomness, so it is
checked against the shipped embeddings by value. Retraining is stochastic and
platform-dependent; it is checked by rank correlation.
"""
from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import spearmanr

from ZF import pipeline, view_b
from ZF.graphs import build_edges, load_graph_cache, read_xyz

RETRAIN_TOLERANCE = 0.75


@pytest.fixture(scope="module")
def graphs(data_dir):
    return load_graph_cache(data_dir / "view_b/graphs")


def test_every_graph_is_connected_enough_to_train(graphs):
    for key, (z, pos, edges) in graphs.items():
        assert edges.shape[1] > 0, f"{key} has no edges"
        assert edges.shape[1] / len(z) >= 5.0, f"{key} is too sparse"


def test_graph_coordinates_are_in_angstrom(graphs):
    for key, (_, pos, edges) in graphs.items():
        src, dst = edges
        distances = (pos[src] - pos[dst]).norm(dim=-1)
        assert float(distances.min()) > 0.5, f"{key} has implausibly short bonds"


def test_edges_rebuild_from_geometry(data_dir, graphs):
    z, pos = read_xyz(data_dir / "geometries/Ala.xyz")
    pos = pos - pos.mean(axis=0, keepdims=True)
    rebuilt = build_edges(pos)
    assert rebuilt.shape[1] == graphs["ALA"][2].shape[1]


def test_checkpoint_reproduces_shipped_embeddings(data_dir):
    keys, embeddings = view_b.embed_from_checkpoint(data_dir)
    shipped = np.load(data_dir / "view_b/embeddings.npy")
    assert embeddings.shape == shipped.shape
    assert np.allclose(embeddings, shipped, atol=1e-5)


def test_shipped_embeddings_are_not_collapsed(data_dir):
    shipped = np.load(data_dir / "view_b/embeddings.npy")
    live = (shipped.std(axis=0) > view_b.VARIANCE_FLOOR).sum()
    assert live == shipped.shape[1]


@pytest.mark.slow
def test_retrain_reproduces_ordering_within_tolerance(data_dir, graphs):
    import pandas as pd

    shipped = pd.read_csv(data_dir / "coordinate/zf_coordinate.csv").set_index("aa_key")["ZF"]
    keys = list(shipped.index)
    embeddings = view_b.train(graphs, keys, seed=view_b.PRODUCTION_SEED)

    full = pipeline.load_descriptors(data_dir).set_index("aa_key")
    df = full.loc[keys, [c for c in full.columns if not c.startswith("B_")]]
    block = pd.DataFrame(
        embeddings,
        columns=[f"B_e{i:03d}" for i in range(embeddings.shape[1])],
        index=df.index,
    )
    zf = pipeline.compute_zf(pd.concat([df, block], axis=1).reset_index())["zf"]

    rho = abs(spearmanr(zf.loc[keys], shipped.loc[keys]).statistic)
    assert rho >= RETRAIN_TOLERANCE, f"retrained ordering rho={rho:.3f}"
