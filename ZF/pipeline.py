"""Coordinate construction and the observable analysis.

ZF is built from the merged descriptor table: View A (surface electrostatics and
molecular shape), View B (learned geometric embedding), and the two View C blocks
(hydration means and dispersions). The views are fused and the coordinate is the
first non-trivial eigenvector of the fused network's random-walk Laplacian.

The eigenvector sign is arbitrary, so it is fixed by requiring positive rank
correlation with the polar fraction of the sampled molecular surface.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from ZF import fusion

ATOMIC_MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06, "P": 30.974}

THREE_LETTER = {
    "ALA": "Ala", "ARG": "Arg", "ASN": "Asn", "ASP": "Asp", "CYS": "Cys",
    "GLN": "Gln", "GLU": "Glu", "GLY": "Gly", "ILE": "Ile", "LEU": "Leu",
    "LYS": "Lys", "MET": "Met", "PHE": "Phe", "PRO": "Pro", "SER": "Ser",
    "THR": "Thr", "TRP": "Trp", "TYR": "Tyr", "VAL": "Val",
}

SIGN_ANCHOR_COLUMN = "A_sasa_apolar_ratio"


def load_descriptors(data_dir, embeddings=None):
    """Load the merged descriptor table, optionally replacing the View B block.

    Parameters
    ----------
    data_dir : path-like
        The package data directory.
    embeddings : ndarray of shape (n_residues, n_dims), optional
        View B embeddings to substitute for the shipped block, ordered to match
        the descriptor table.

    Returns
    -------
    DataFrame
        Columns are aa_key plus the prefixed descriptor blocks.
    """
    data_dir = Path(data_dir)
    df = pd.read_csv(data_dir / "descriptors/descriptors_merged.csv")
    if embeddings is None:
        return df
    base = df[[c for c in df.columns if not c.startswith("B_")]]
    block = pd.DataFrame(
        embeddings,
        columns=[f"B_e{i:03d}" for i in range(embeddings.shape[1])],
        index=base.index,
    )
    return pd.concat([base, block], axis=1)


def compute_zf(df, weights=None, n_iter=40):
    """Compute the ZF coordinate from a merged descriptor table.

    Parameters
    ----------
    df : DataFrame
        Descriptor table with an aa_key column and prefixed view blocks.
    weights : dict of {str: float}, optional
        Per-view weights; defaults to fusion.VIEW_WEIGHTS.
    n_iter : int
        Diffusion iteration cap.

    Returns
    -------
    dict
        Keys: 'zf' (Series indexed by aa_key), 'eigengaps', 'spectrum',
        'iterations', 'anchor_rho'.
    """
    weights = weights or fusion.VIEW_WEIGHTS
    view_cols = fusion.detect_views(df)
    S_list, W_list, tags = fusion.build_view_kernels(df, view_cols)
    W_fused, diags, selected = fusion.fuse(
        S_list, W_list, [weights[t] for t in tags], n_iter=n_iter
    )

    vec, _ = fusion.fiedler(W_fused)
    polar_fraction = 1.0 - df[SIGN_ANCHOR_COLUMN].to_numpy(float)
    if spearmanr(vec, polar_fraction).statistic < 0:
        vec = -vec

    spectrum = np.asarray(diags[selected - 1]["laplacian_eigenvalues"])
    return {
        "zf": pd.Series(vec, index=df["aa_key"].to_numpy(), name="ZF"),
        "eigengaps": fusion.eigengap_profile(spectrum),
        "spectrum": spectrum,
        "iterations": selected,
        "anchor_rho": float(spearmanr(vec, polar_fraction).statistic),
    }


def molecular_size(data_dir, residues):
    """Heavy-atom count and molecular weight from the shipped geometries.

    Parameters
    ----------
    data_dir : path-like
    residues : sequence of str
        Upper-case three-letter keys, e.g. 'ALA'.

    Returns
    -------
    DataFrame
        Indexed by residue, columns n_heavy and molecular_weight (g/mol).
    """
    data_dir = Path(data_dir)
    rows = {}
    for aa in residues:
        lines = (data_dir / f"geometries/{THREE_LETTER[aa]}.xyz").read_text().splitlines()
        n = int(lines[0].split()[0])
        symbols = [ln.split()[0] for ln in lines[2 : 2 + n]]
        rows[aa] = {
            "n_heavy": sum(1 for s in symbols if s != "H"),
            "molecular_weight": sum(ATOMIC_MASS[s] for s in symbols),
        }
    return pd.DataFrame.from_dict(rows, orient="index")


def partial_spearman(x, y, controls):
    """Spearman partial correlation, controlling for one or more variables.

    Computed as the Pearson partial correlation of the rank-transformed inputs.

    Parameters
    ----------
    x, y : array-like of shape (n,)
    controls : sequence of array-like
        Variables to control for; may be empty.

    Returns
    -------
    float
    """
    xr, yr = rankdata(x), rankdata(y)
    if not len(controls):
        return float(np.corrcoef(xr, yr)[0, 1])
    Zr = np.column_stack([rankdata(z) for z in controls])
    A = np.column_stack([np.ones(len(xr)), Zr])
    rx = xr - A @ np.linalg.lstsq(A, xr, rcond=None)[0]
    ry = yr - A @ np.linalg.lstsq(A, yr, rcond=None)[0]
    return float(np.corrcoef(rx, ry)[0, 1])


def spearman_with_interval(x, y, seed, n_bootstrap=10000, n_permutation=10000):
    """Spearman correlation with a bootstrap interval and a permutation p-value.

    Parameters
    ----------
    x, y : ndarray of shape (n,)
    seed : int
        Seed for the shared random generator.
    n_bootstrap, n_permutation : int
        Resample counts.

    Returns
    -------
    dict
        Keys: 'spearman', 'ci95', 'permutation_p', 'n'.
    """
    rng = np.random.default_rng(seed)
    n = len(x)
    observed = spearmanr(x, y).statistic

    draws = []
    for _ in range(n_bootstrap):
        idx = rng.integers(0, n, n)
        if len(np.unique(idx)) < 3:
            continue
        r = spearmanr(x[idx], y[idx]).statistic
        if np.isfinite(r):
            draws.append(r)
    lo, hi = np.percentile(draws, [2.5, 97.5])

    exceed = sum(
        abs(spearmanr(x, rng.permutation(y)).statistic) >= abs(observed)
        for _ in range(n_permutation)
    )
    return {
        "spearman": float(observed),
        "ci95": [float(lo), float(hi)],
        "permutation_p": float((exceed + 1) / (n_permutation + 1)),
        "n": int(n),
    }


def load_observables(data_dir, residues):
    """Load the two observable tables, aligned to the available residues.

    Returns
    -------
    dict of {str: (list of str, ndarray)}
        Residue keys present in each table, and the observable values.
    """
    data_dir = Path(data_dir)
    tables = {
        "iri_mean_grain_size": (
            pd.read_csv(data_dir / "observables/iri_mean_grain_size.csv", comment="#"),
            "MGS_percent",
        ),
        "caco3_nucleation_time": (
            pd.read_csv(data_dir / "observables/caco3_nucleation_time.csv", comment="#"),
            "nucleation_time_1e3_s",
        ),
    }
    out = {}
    for name, (table, column) in tables.items():
        table = table.set_index("AA_three_letter")
        present = [a for a in residues if THREE_LETTER[a] in table.index]
        out[name] = (present, table.loc[[THREE_LETTER[a] for a in present], column].to_numpy(float))
    return out
