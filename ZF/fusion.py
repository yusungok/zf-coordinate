"""Similarity network fusion and spectral embedding.

Implements the fusion of Wang et al. (2014), Nature Methods 11:333-337. Each view
contributes a full status matrix P and a sparse local kernel S restricted to the K
nearest neighbours. The sparse kernel is built once and held fixed; the diffusion
carries only the status matrices:

    P_v^(t+1) = S_v ((1 / (m - 1)) sum_{u != v} P_u^(t)) S_v^T

Status matrices use the diagonal-preserving normalization of the same reference,
P(i, j) = W(i, j) / (2 sum_{k != i} W(i, k)) for j != i, with P(i, i) = 1/2.
"""
from __future__ import annotations

import numpy as np
from scipy.sparse.csgraph import connected_components, shortest_path
from sklearn.decomposition import PCA
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.preprocessing import RobustScaler, StandardScaler

VIEW_WEIGHTS = {"A": 1.0, "B": 1.0, "Cmean": 0.85, "Cstd": 0.65}
K_NEIGHBOURS = 7
TAG_ORDER = ["A", "B", "Cmean", "Cstd"]
VIEW_PREFIXES = {"A": "A_", "B": "B_", "Cmean": "Cmean_", "Cstd": "Cstd_"}

_EPS = 1e-12


def clip_percentile(X, low=1.0, high=99.0):
    """Winsorize each column to the [low, high] percentile range.

    Parameters
    ----------
    X : ndarray of shape (n_samples, n_features)
    low, high : float
        Percentiles, in [0, 100].

    Returns
    -------
    ndarray
        Winsorized copy of X.
    """
    lo = np.nanpercentile(X, low, axis=0)
    hi = np.nanpercentile(X, high, axis=0)
    return np.minimum(np.maximum(X, lo), hi)


def drop_near_constant(X, cols, thr=1e-8):
    """Drop columns whose standard deviation is at or below thr.

    Returns
    -------
    (ndarray, list of str)
        Filtered matrix and the surviving column names.
    """
    keep = np.nanstd(X, axis=0) > thr
    return X[:, keep], [c for c, k in zip(cols, keep) if k]


def impute_mean(X):
    """Replace NaN entries with their column mean, or zero for all-NaN columns.

    Returns
    -------
    ndarray
    """
    Xf = X.copy()
    with np.errstate(invalid="ignore"):
        cm = np.nanmean(Xf, axis=0)
    cm = np.where(np.isnan(cm), 0.0, cm)
    idx = np.where(np.isnan(Xf))
    Xf[idx] = np.take(cm, idx[1])
    return Xf


def preprocess_view(name, X, pca_var=0.95, epsilon=1e-6, log=None):
    """Scale one view's descriptor block to a comparable numeric range.

    View A is standardized. View B is whitened by PCA retaining pca_var of the
    variance, then standardized. The two View C blocks are robust-scaled on the
    interquartile range; Cstd is offset by epsilon first because its columns are
    dispersions bounded below by zero.

    Parameters
    ----------
    name : {'A', 'B', 'Cmean', 'Cstd'}
    X : ndarray of shape (n_samples, n_features)
    pca_var : float
        Variance retained by the View B PCA.
    epsilon : float
        Offset applied to Cstd before scaling.
    log : dict, optional
        Populated with per-view column counts.

    Returns
    -------
    ndarray
        Scaled block.
    """
    Xc = clip_percentile(X, 1.0, 99.0)
    Xd, kept = drop_near_constant(Xc, [f"c{i}" for i in range(Xc.shape[1])], thr=1e-8)
    if log is not None:
        log[name] = {
            "dropped_near_constant": int(Xc.shape[1] - len(kept)),
            "n_cols_in": int(Xc.shape[1]),
            "n_cols_kept": int(len(kept)),
        }
    Xi = impute_mean(Xd)

    if name == "B":
        pca = PCA(whiten=True, svd_solver="full", n_components=pca_var, random_state=42)
        Xp = pca.fit_transform(Xi)
        if log is not None:
            log[name]["pca_components"] = int(Xp.shape[1])
            log[name]["explained_var"] = float(np.sum(pca.explained_variance_ratio_))
        return StandardScaler().fit_transform(Xp)
    if name == "Cmean":
        return RobustScaler(quantile_range=(25.0, 75.0)).fit_transform(Xi)
    if name == "Cstd":
        return RobustScaler(quantile_range=(25.0, 75.0)).fit_transform(Xi + epsilon)
    return StandardScaler().fit_transform(Xi)


def knn_affinity(W, k):
    """Sparse local kernel: keep the k largest off-diagonal entries per row.

    The result is symmetrized elementwise by maximum and row-normalized.

    Parameters
    ----------
    W : ndarray of shape (n, n)
        Non-negative affinity matrix.
    k : int
        Neighbourhood size.

    Returns
    -------
    ndarray of shape (n, n)
    """
    n = W.shape[0]
    k_eff = max(0, min(int(k), n - 1))
    A = np.zeros_like(W)
    Wm = W.copy()
    np.fill_diagonal(Wm, -np.inf)
    top = np.argpartition(-Wm, k_eff - 1, axis=1)[:, :k_eff]
    rows = np.repeat(np.arange(n), k_eff)
    A[rows, top.ravel()] = W[rows, top.ravel()]
    A = np.maximum(A, A.T)
    return A / (A.sum(axis=1, keepdims=True) + _EPS)


def detect_views(df):
    """Map each view tag to the descriptor columns carrying its prefix.

    Returns
    -------
    dict of {str: list of str}
    """
    out = {}
    for tag, prefix in VIEW_PREFIXES.items():
        cols = [c for c in df.columns if c.startswith(prefix)]
        if cols:
            out[tag] = cols
    return out


def normalize_status(W):
    """Diagonal-preserving row normalization of an affinity matrix.

    Off-diagonal entries are W(i, j) / (2 sum_{k != i} W(i, k)); the diagonal is
    set to 1/2.

    Parameters
    ----------
    W : ndarray of shape (n, n)

    Returns
    -------
    ndarray of shape (n, n)
    """
    A = W.copy()
    np.fill_diagonal(A, 0.0)
    off = A.sum(axis=1, keepdims=True)
    P = A / (2.0 * off + _EPS)
    np.fill_diagonal(P, 0.5)
    return P


def combine(P_list, weights):
    """Weighted mean of status matrices, row-normalized.

    Returns
    -------
    ndarray of shape (n, n)
    """
    w = np.asarray(weights, float)
    W = sum(P * wi for P, wi in zip(P_list, w)) / (w.sum() + _EPS)
    return W / (W.sum(axis=1, keepdims=True) + _EPS)


def build_view_kernels(df, view_cols, log=None):
    """Build the fixed sparse kernel and full affinity for each view.

    Affinities are cosine similarities clipped at zero; fusion requires
    non-negative affinities for the status normalization to be well defined.

    Parameters
    ----------
    df : DataFrame
        Descriptor table, one row per residue.
    view_cols : dict of {str: list of str}
        Output of detect_views.
    log : dict, optional
        Passed through to preprocess_view.

    Returns
    -------
    (list of ndarray, list of ndarray, list of str)
        Sparse kernels, affinities, and the tags used, in TAG_ORDER.
    """
    S_list, W_list, tags = [], [], []
    for tag in TAG_ORDER:
        cols = view_cols.get(tag, [])
        if not cols:
            continue
        X = df[cols].select_dtypes(include=[np.number]).values.astype(float)
        Xz = preprocess_view(tag, X, log=log)
        if Xz.shape[1] == 0:
            raise ValueError(f"view {tag} has no surviving columns after preprocessing")
        W = np.clip(cosine_similarity(Xz), 0.0, None)
        np.fill_diagonal(W, 0.0)
        S_list.append(knn_affinity(W, K_NEIGHBOURS))
        W_list.append(W)
        tags.append(tag)
    return S_list, W_list, tags


def fuse(S_list, W_list, weights, n_iter=40, tol=1e-6):
    """Run the fusion diffusion to convergence or n_iter iterations.

    Parameters
    ----------
    S_list, W_list : list of ndarray
        Sparse kernels and affinities from build_view_kernels.
    weights : sequence of float
        Per-view weights, aligned with S_list.
    n_iter : int
        Iteration cap.
    tol : float
        Convergence threshold on the Frobenius change of the fused matrix.

    Returns
    -------
    (ndarray, list of dict, int)
        Fused matrix at the selected iteration, per-iteration diagnostics, and
        the 1-based index of that iteration.
    """
    m = len(S_list)
    P = [normalize_status(W) for W in W_list]
    W_prev = combine(P, weights)
    diags, history = [], []

    for t in range(n_iter):
        P = [
            normalize_status(S_list[v] @ (sum(P[u] for u in range(m) if u != v) / (m - 1)) @ S_list[v].T)
            for v in range(m)
        ]
        W_fused = combine(P, weights)
        diags.append(_diagnostics(t + 1, W_fused, W_prev))
        history.append(W_fused)
        W_prev = W_fused

    deltas = [d["frobenius_delta"] for d in diags]
    selected = next((i + 1 for i, v in enumerate(deltas) if v < tol), len(deltas))
    return history[selected - 1], diags, selected


def _symmetrize(W):
    return 0.5 * (W + W.T)


def laplacian_spectrum(W):
    """Eigenvalues of the random-walk Laplacian of W.

    Computed through the symmetric normalized Laplacian, which is similar to
    L_rw and therefore has the same spectrum.

    Returns
    -------
    ndarray
        Eigenvalues in ascending order, clipped at zero.
    """
    Ws = _symmetrize(W)
    d_inv_sqrt = 1.0 / np.sqrt(np.maximum(Ws.sum(axis=1), _EPS))
    L = np.eye(len(Ws)) - (d_inv_sqrt[:, None] * Ws * d_inv_sqrt[None, :])
    return np.clip(np.linalg.eigvalsh(_symmetrize(L)), 0.0, None)


def fiedler(W):
    """First non-trivial eigenvector of the random-walk Laplacian of W.

    The sign is arbitrary and must be fixed by the caller against a reference
    quantity.

    Returns
    -------
    (ndarray, ndarray)
        Eigenvector of length n, and the full eigenvalue spectrum.
    """
    Ws = _symmetrize(W)
    d_inv_sqrt = 1.0 / np.sqrt(np.maximum(Ws.sum(axis=1), _EPS))
    L = np.eye(len(Ws)) - (d_inv_sqrt[:, None] * Ws * d_inv_sqrt[None, :])
    ev, vec = np.linalg.eigh(_symmetrize(L))
    return vec[:, 1] * d_inv_sqrt, ev


def eigengap_profile(ev):
    """Relative gaps between consecutive non-trivial Laplacian eigenvalues.

    delta_k = (lambda_(k+1) - lambda_k) / lambda_(k+1), with the trivial leading
    eigenvalue dropped.

    Parameters
    ----------
    ev : ndarray
        Ascending eigenvalues.

    Returns
    -------
    list of float
    """
    nt = ev[1:]
    return [
        float((nt[k + 1] - nt[k]) / nt[k + 1]) if nt[k + 1] > _EPS else 0.0
        for k in range(len(nt) - 1)
    ]


def _diagnostics(t, W, W_prev):
    Ws = _symmetrize(W)
    sv = np.linalg.svd(Ws, compute_uv=False)
    s1 = sv[0] if sv[0] > 0 else 1.0
    return {
        "iteration": t,
        "rank": int(np.sum(sv > 1e-10 * s1)),
        "sigma2_over_sigma1": float(sv[1] / s1) if len(sv) > 1 else 0.0,
        "max_row_l1": float(max(np.abs(W[i][None, :] - W).sum(axis=1).max() for i in range(len(W)))),
        "frobenius_delta": float(np.linalg.norm(W - W_prev, ord="fro")),
        "laplacian_eigenvalues": laplacian_spectrum(W).tolist(),
    }


def graph_stats(S_list, tags):
    """Degree and diameter of each view's symmetrized neighbourhood graph.

    Returns
    -------
    dict
        One entry per tag plus 'union', 'n', and 'complete_degree'.
    """
    n = S_list[0].shape[0]
    union = np.zeros((n, n))
    out = {}
    for S, tag in zip(S_list, tags):
        A = ((S + S.T) > 0).astype(float)
        np.fill_diagonal(A, 0)
        union = np.maximum(union, A)
        out[tag] = _one_graph(A)
    out["union"] = _one_graph(union)
    out["n"] = n
    out["complete_degree"] = n - 1
    return out


def _one_graph(A):
    ncomp, _ = connected_components(A, directed=False)
    if ncomp == 1:
        D = shortest_path(A, method="D", directed=False, unweighted=True)
        diameter = float(D[np.isfinite(D)].max())
    else:
        diameter = float("inf")
    deg = A.sum(axis=1)
    return {
        "mean_degree": float(deg.mean()),
        "min_degree": float(deg.min()),
        "max_degree": float(deg.max()),
        "n_components": int(ncomp),
        "diameter": diameter,
    }
