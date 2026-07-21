"""The coordinate derived from shipped inputs matches the shipped coordinate."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.stats import spearmanr

from ZF import pipeline
from ZF.fusion import VIEW_WEIGHTS, detect_views, eigengap_profile


@pytest.fixture(scope="module")
def derived(data_dir):
    embeddings = np.load(data_dir / "view_b/embeddings.npy")
    df = pipeline.load_descriptors(data_dir, embeddings=embeddings)
    return pipeline.compute_zf(df)


@pytest.fixture(scope="module")
def shipped(data_dir):
    return pd.read_csv(data_dir / "coordinate/zf_coordinate.csv").set_index("aa_key")["ZF"]


def test_matches_shipped_coordinate(derived, shipped):
    got = derived["zf"].loc[shipped.index]
    assert np.allclose(got.to_numpy(), shipped.to_numpy(), atol=1e-10)


def test_ordering_is_identical(derived, shipped):
    got = derived["zf"].loc[shipped.index]
    assert spearmanr(got, shipped).statistic == pytest.approx(1.0)


def test_sign_anchor_is_positive(derived):
    assert derived["anchor_rho"] > 0


def test_diffusion_converges(derived):
    assert 1 <= derived["iterations"] <= 40


def test_no_eigengap_reaches_one_tenth(derived):
    assert max(derived["eigengaps"][:5]) < 0.10


def test_all_four_view_blocks_present(data_dir):
    df = pipeline.load_descriptors(data_dir)
    assert set(detect_views(df)) == set(VIEW_WEIGHTS)


def test_eigengap_profile_on_known_spectrum():
    gaps = eigengap_profile(np.array([0.0, 1.0, 2.0, 4.0]))
    assert gaps == pytest.approx([0.5, 0.5])
