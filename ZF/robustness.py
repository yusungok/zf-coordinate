"""Stability of the coordinate under resampling of the residue set.

Each replicate refits the entire chain, including the encoder retrain, so the
reported spread includes the encoder's own initialization variance rather than
holding it fixed. Replicates are compared to the reference coordinate by rank
correlation over the residues they share.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ZF import pipeline, view_b
from ZF.graphs import load_graph_cache

SUBSAMPLE_SIZE = 15
SUBSAMPLE_REPLICATES = 50
RESAMPLE_SEED = 20260719


def coordinate_for_subset(data_dir, graphs, keys, seed=view_b.PRODUCTION_SEED):
    """Refit the whole chain on a subset of residues and return the coordinate.

    Parameters
    ----------
    data_dir : path-like
    graphs : dict
        Output of load_graph_cache.
    keys : sequence of str
        Residue keys to fit on.
    seed : int
        Encoder seed.

    Returns
    -------
    Series or None
        The coordinate indexed by residue key, or None if the encoder collapsed
        or a view lost all its columns.
    """
    try:
        embeddings = view_b.train(graphs, list(keys), seed=seed)
    except view_b.CollapsedEmbedding:
        return None

    full = pipeline.load_descriptors(data_dir).set_index("aa_key")
    df = full.loc[list(keys), [c for c in full.columns if not c.startswith("B_")]].copy()
    for i in range(embeddings.shape[1]):
        df[f"B_e{i:03d}"] = embeddings[:, i]

    try:
        return pipeline.compute_zf(df.reset_index())["zf"]
    except ValueError:
        return None


def run(data_dir, out_dir, mode="quick", n_subsample=SUBSAMPLE_REPLICATES):
    """Run the stability suite and write a JSON result file.

    Parameters
    ----------
    data_dir : path-like
    out_dir : path-like
    mode : {'quick', 'full'}
        'quick' runs leave-one-out only; 'full' adds the subsample arm.
    n_subsample : int
        Subsample replicates in full mode.

    Returns
    -------
    dict
        The written result structure.
    """
    data_dir, out_dir = Path(data_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    reference = pd.read_csv(data_dir / "coordinate/zf_coordinate.csv").set_index("aa_key")["ZF"]
    keys = list(reference.index)
    graphs = load_graph_cache(data_dir / "view_b/graphs")
    rng = np.random.default_rng(RESAMPLE_SEED)

    result = {"mode": mode, "seed": RESAMPLE_SEED}

    leave_one_out = {}
    for dropped in keys:
        subset = [k for k in keys if k != dropped]
        z = coordinate_for_subset(data_dir, graphs, subset)
        if z is None:
            leave_one_out[dropped] = None
            continue
        leave_one_out[dropped] = abs(spearmanr(z.values, reference.loc[subset].values).statistic)
    usable = [v for v in leave_one_out.values() if v is not None]
    result["leave_one_out"] = {
        "per_residue": leave_one_out,
        "n_usable": len(usable),
        "median": float(np.median(usable)),
        "p5": float(np.percentile(usable, 5)),
        "min": float(np.min(usable)),
    }

    if mode == "full":
        values = []
        for _ in range(n_subsample):
            subset = sorted(rng.choice(keys, SUBSAMPLE_SIZE, replace=False).tolist())
            z = coordinate_for_subset(data_dir, graphs, subset)
            if z is None:
                continue
            values.append(abs(spearmanr(z.values, reference.loc[subset].values).statistic))
        result["subsample"] = {
            "size": SUBSAMPLE_SIZE,
            "replicates": n_subsample,
            "n_usable": len(values),
            "median": float(np.median(values)),
            "p5": float(np.percentile(values, 5)),
            "min": float(np.min(values)),
            "values": [float(v) for v in values],
        }

    (out_dir / f"robustness_{mode}.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8", newline="\n"
    )
    return result


def seed_sweep(data_dir, out_dir, seeds):
    """Refit the encoder across seeds and report the spread of the coordinate.

    Parameters
    ----------
    data_dir : path-like
    out_dir : path-like
    seeds : sequence of int

    Returns
    -------
    dict
        Collapse count and the pairwise rank-correlation summary.
    """
    data_dir, out_dir = Path(data_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    reference = pd.read_csv(data_dir / "coordinate/zf_coordinate.csv").set_index("aa_key")["ZF"]
    keys = list(reference.index)
    graphs = load_graph_cache(data_dir / "view_b/graphs")

    coordinates = {}
    collapsed = []
    for seed in seeds:
        z = coordinate_for_subset(data_dir, graphs, keys, seed=seed)
        if z is None:
            collapsed.append(int(seed))
        else:
            coordinates[int(seed)] = z

    pairwise = [
        abs(spearmanr(a.values, b.values).statistic)
        for i, a in enumerate(coordinates.values())
        for j, b in enumerate(coordinates.values())
        if i < j
    ]
    result = {
        "n_seeds": len(seeds),
        "n_collapsed": len(collapsed),
        "collapsed_seeds": collapsed,
        "pairwise_rho": {
            "median": float(np.median(pairwise)) if pairwise else None,
            "p5": float(np.percentile(pairwise, 5)) if pairwise else None,
        },
        "vs_reference": {
            str(seed): float(abs(spearmanr(z.values, reference.loc[keys].values).statistic))
            for seed, z in coordinates.items()
        },
    }
    (out_dir / "seed_sweep.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8", newline="\n"
    )
    return result
