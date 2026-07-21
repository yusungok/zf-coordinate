"""Properties of the fusion and spectral embedding on small constructed inputs."""
from __future__ import annotations

import numpy as np
import pytest

from ZF import fusion


@pytest.fixture
def two_block_affinity():
    rng = np.random.default_rng(0)
    n = 12
    labels = np.array([0] * 6 + [1] * 6)
    W = np.where(labels[:, None] == labels[None, :], 0.9, 0.1)
    W = W + rng.normal(scale=0.01, size=(n, n))
    W = np.clip(0.5 * (W + W.T), 0.0, None)
    np.fill_diagonal(W, 0.0)
    return W, labels


def test_status_normalization_has_half_diagonal(two_block_affinity):
    W, _ = two_block_affinity
    P = fusion.normalize_status(W)
    assert np.allclose(np.diag(P), 0.5)


def test_status_normalization_rows_sum_to_one(two_block_affinity):
    W, _ = two_block_affinity
    assert np.allclose(fusion.normalize_status(W).sum(axis=1), 1.0)


def test_knn_affinity_is_symmetric_and_sparse(two_block_affinity):
    W, _ = two_block_affinity
    S = fusion.knn_affinity(W, 3)
    support = (S > 0).astype(int)
    assert np.array_equal(support, support.T)
    assert support.sum() < W.size


def test_fusion_does_not_collapse_to_rank_one(two_block_affinity):
    W, _ = two_block_affinity
    S = fusion.knn_affinity(W, 4)
    fused, diagnostics, selected = fusion.fuse([S, S], [W, W], [1.0, 1.0], n_iter=20)
    assert diagnostics[selected - 1]["rank"] > 1
    assert np.all(np.isfinite(fused))


def test_fiedler_separates_two_blocks(two_block_affinity):
    W, labels = two_block_affinity
    vec, _ = fusion.fiedler(W)
    sign = np.sign(vec - np.median(vec))
    agreement = np.mean(sign[labels == 0] == sign[labels == 0][0])
    assert agreement == pytest.approx(1.0)


def test_laplacian_spectrum_is_non_negative_and_starts_near_zero(two_block_affinity):
    W, _ = two_block_affinity
    ev = fusion.laplacian_spectrum(W)
    assert np.all(ev >= 0)
    assert ev[0] == pytest.approx(0.0, abs=1e-8)
    assert np.all(np.diff(ev) >= -1e-12)


def test_preprocess_view_drops_constant_columns():
    X = np.column_stack([np.arange(10.0), np.ones(10), np.arange(10.0) ** 2])
    log = {}
    out = fusion.preprocess_view("A", X, log=log)
    assert out.shape[1] == 2
    assert log["A"]["dropped_near_constant"] == 1


def test_impute_mean_fills_nan():
    X = np.array([[1.0, np.nan], [3.0, 2.0]])
    assert np.allclose(fusion.impute_mean(X), [[1.0, 2.0], [3.0, 2.0]])


def test_clip_percentile_bounds_outliers():
    X = np.concatenate([np.zeros(98), [1e6, -1e6]]).reshape(-1, 1)
    assert np.abs(fusion.clip_percentile(X)).max() < 1e6
