"""Segmentation of the molecular surface potential into patches.

Surface sample points are split by the sign of the electrostatic potential and
clustered within each sign by DBSCAN over scaled coordinates and potential. The
patches measure how unevenly the potential is distributed over the surface.

Patch size is the number of sample points in the patch. The isodensity mesh is
uniform, so this tracks patch area, but it is a count and not an area in squared
Angstrom.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.cluster import DBSCAN

COORDINATE_SCALE = 1.5
DBSCAN_EPS = 1.0
DBSCAN_MIN_SAMPLES = 20
MIN_POINTS_PER_SIGN = 50

DESCRIPTOR_COLUMNS = [
    "mep_patch_count_pos",
    "mep_patch_count_neg",
    "mep_patch_area_gini",
    "mep_patch_contrast",
    "mep_sigma",
    "mep_bipolarity",
    "mep_patch_hetero_index",
    "mep_coverage",
]


def gini(values):
    """Gini coefficient of a non-negative array.

    Parameters
    ----------
    values : array-like

    Returns
    -------
    float
        Zero for an empty or all-zero input, NaN for zero length.
    """
    x = np.sort(np.asarray(values, float))
    n = len(x)
    if n == 0:
        return np.nan
    cum = np.cumsum(x)
    return (n + 1 - 2 * np.sum(cum) / cum[-1]) / n if cum[-1] > 0 else 0.0


def _cluster_one_sign(sub):
    if len(sub) < MIN_POINTS_PER_SIGN:
        return 0, []
    X = sub[["x", "y", "z", "V_mep"]].to_numpy()
    X[:, :3] /= COORDINATE_SCALE
    labels = DBSCAN(eps=DBSCAN_EPS, min_samples=DBSCAN_MIN_SAMPLES).fit_predict(X)
    sub = sub.copy()
    sub["patch_id"] = labels
    patches = []
    for pid in sorted(set(labels)):
        if pid == -1:
            continue
        block = sub[sub["patch_id"] == pid]
        patches.append(
            {
                "patch_id": int(pid),
                "size": float(block["point_weight"].sum()),
                "V_mean": float(block["V_mep"].mean()),
                "V_std": float(block["V_mep"].std(ddof=0)),
                "V_max": float(block["V_mep"].max()),
                "V_min": float(block["V_mep"].min()),
            }
        )
    return len(patches), patches


def summarize(df):
    """Compute patch descriptors from a table of surface sample points.

    Parameters
    ----------
    df : DataFrame
        Columns x, y, z (Angstrom), V_mep (atomic units), point_weight.

    Returns
    -------
    (list of dict, list of dict, dict)
        Positive patches, negative patches, and the descriptor summary.
    """
    base = df[np.isfinite(df["V_mep"])].copy()
    coverage = len(base) / max(1, len(df))

    n_pos, pos_patches = _cluster_one_sign(base[base["V_mep"] > 0.0])
    n_neg, neg_patches = _cluster_one_sign(base[base["V_mep"] < 0.0])

    potential = base["V_mep"].to_numpy()
    v05, v95 = np.percentile(potential, [5, 95]) if len(potential) else (np.nan, np.nan)
    contrast = v95 - v05 if np.isfinite(v95) and np.isfinite(v05) else np.nan
    sigma = float(np.nanstd(potential)) if len(potential) else np.nan

    pos = base[base["V_mep"] > 0.0]["V_mep"]
    neg = base[base["V_mep"] < 0.0]["V_mep"]
    bipolarity = abs(float(pos.mean()) if len(pos) else 0.0) + abs(
        float(neg.mean()) if len(neg) else 0.0
    )
    g = gini([p["size"] for p in pos_patches + neg_patches])

    hetero = (
        0.5 * (contrast if np.isfinite(contrast) else 0.0)
        + 0.3 * (g if np.isfinite(g) else 0.0)
        + 0.2 * (sigma if np.isfinite(sigma) else 0.0)
    )

    summary = {
        "mep_patch_count_pos": int(n_pos),
        "mep_patch_count_neg": int(n_neg),
        "mep_patch_area_gini": float(g),
        "mep_patch_contrast": float(contrast),
        "mep_sigma": float(sigma),
        "mep_bipolarity": float(bipolarity),
        "mep_patch_hetero_index": float(hetero),
        "mep_coverage": float(coverage),
    }
    return pos_patches, neg_patches, summary


def summarize_points(xyz_angstrom, potential):
    """Patch descriptors from raw coordinate and potential arrays.

    Parameters
    ----------
    xyz_angstrom : ndarray of shape (n_points, 3)
    potential : ndarray of shape (n_points,)
        Electrostatic potential in atomic units.

    Returns
    -------
    dict
        The descriptor summary.
    """
    df = pd.DataFrame(
        {
            "x": xyz_angstrom[:, 0],
            "y": xyz_angstrom[:, 1],
            "z": xyz_angstrom[:, 2],
            "point_weight": 1.0,
            "V_mep": potential,
        }
    )
    return summarize(df)[2]
