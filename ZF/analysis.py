"""Correlation of the coordinate with the observables, and the size controls.

Each observable is reported at zero order with a bootstrap interval and a
permutation p-value, again with molecular size partialled out, and alongside the
established amino-acid scales measured on the same residues.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ZF import pipeline

ANALYSIS_SEED = 20260719

COMPARATOR_SCALES = ["KD", "WW", "HoppWoods", "Eisenberg", "Volume_A3", "SASA_A2"]

SIZE_CONTROLS = ["sasa", "molecular_weight", "n_heavy"]


def run(data_dir, out_dir, n_bootstrap=10000, n_permutation=10000):
    """Run the full observable analysis and write a JSON result file.

    Parameters
    ----------
    data_dir : path-like
        The package data directory.
    out_dir : path-like
        Destination directory for observables.json.
    n_bootstrap, n_permutation : int
        Resample counts.

    Returns
    -------
    dict
        The written result structure.
    """
    data_dir, out_dir = Path(data_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    embeddings = np.load(data_dir / "view_b/embeddings.npy")
    df = pipeline.load_descriptors(data_dir, embeddings=embeddings)
    result = pipeline.compute_zf(df)
    zf = result["zf"]
    residues = list(zf.index)

    size = pipeline.molecular_size(data_dir, residues)
    size["sasa"] = df.set_index("aa_key").loc[residues, "A_sasa_total"]
    observables = pipeline.load_observables(data_dir, residues)
    scales = pd.read_csv(data_dir / "observables/comparator_scales.csv", comment="#").set_index(
        "AA_three_letter"
    )

    out = {
        "n_residues": len(residues),
        "eigengaps": [round(g, 6) for g in result["eigengaps"][:3]],
        "diffusion_iterations": result["iterations"],
        "sign_anchor_rho": round(result["anchor_rho"], 6),
        "seed": ANALYSIS_SEED,
        "n_bootstrap": n_bootstrap,
        "n_permutation": n_permutation,
        "coordinate_vs_size": {
            key: float(spearmanr(zf.loc[residues], size.loc[residues, key]).statistic)
            for key in SIZE_CONTROLS
        },
        "observables": {},
        "comparators": {},
    }

    for name, (idx, y) in observables.items():
        x = zf.loc[idx].to_numpy(float)
        entry = pipeline.spearman_with_interval(
            x, y, seed=ANALYSIS_SEED, n_bootstrap=n_bootstrap, n_permutation=n_permutation
        )
        entry["partial"] = {
            key: pipeline.partial_spearman(x, y, [size.loc[idx, key].to_numpy(float)])
            for key in SIZE_CONTROLS
        }
        entry["partial"]["all_size_controls"] = pipeline.partial_spearman(
            x, y, [size.loc[idx, key].to_numpy(float) for key in SIZE_CONTROLS]
        )
        out["observables"][name] = entry

        row = {"ZF": entry["spearman"]}
        for scale in COMPARATOR_SCALES:
            values = scales.loc[[pipeline.THREE_LETTER[a] for a in idx], scale].to_numpy(float)
            row[scale] = float(spearmanr(values, y).statistic)
        out["comparators"][name] = row

    (out_dir / "observables.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8", newline="\n"
    )
    pd.DataFrame({"aa_key": residues, "ZF": zf.loc[residues].to_numpy()}).to_csv(
        out_dir / "zf_coordinate.csv", index=False, lineterminator="\n"
    )
    return out


def descriptor_correlations(data_dir, zf, prefixes=("Cmean_", "Cstd_")):
    """Rank correlation of the coordinate with individual descriptor columns.

    Parameters
    ----------
    data_dir : path-like
    zf : Series
        The coordinate, indexed by residue key.
    prefixes : tuple of str
        Column prefixes to include.

    Returns
    -------
    Series
        Correlations, sorted by descending magnitude.
    """
    df = pipeline.load_descriptors(data_dir).set_index("aa_key")
    residues = list(zf.index)
    out = {}
    for column in df.columns:
        if not column.startswith(prefixes):
            continue
        values = df.loc[residues, column].to_numpy(float)
        if np.std(values) < 1e-12:
            continue
        out[column] = float(spearmanr(zf.loc[residues], values).statistic)
    return pd.Series(out).reindex(pd.Series(out).abs().sort_values(ascending=False).index)
