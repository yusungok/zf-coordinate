"""Optical axis only: can a simple ridge model predict the additive residual I_abs better than the
additive baseline (I = 0) for cycles from a source group it has never seen?

Unit of evaluation: one de-duplicated T2 cycle (distinct or symmetric). Folds: leave one source
label out (dataset+subset; the 2022 table and the 2025 subset 5 share compounds, and any training
cycle that shares a molecule with the test fold is removed). The thermal axis has too few cycles
(5 distinct + 2 symmetric) for any split and is not modelled.
"""
import ast
import csv
from collections import defaultdict

import numpy as np
import pandas as pd
from rdkit import Chem

from match_cycles import RESULTS
from normalize_sources import OUT

CLASSES = [("H", None), ("halogen", "[F,Cl,Br,I]"), ("N_donor", "[NX3;!$(N-C=O);!$(N-S=O);!$(N=*);!$(N#*)]"),
           ("O_donor", "[OX2;!$(O-C=O)]"), ("acceptor", "[$(C=O),$(C#N),$([N+](=O)[O-]),$(C(F)(F)F),$(S(=O)=O)]"),
           ("alkyl", "[CX4]"), ("other", None)]
PATTS = {k: Chem.MolFromSmarts(s) for k, s in CLASSES if s}


def sub_class(smi):
    if smi == "H":
        return "H"
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return "other"
    att = next((a.GetNeighbors()[0] for a in m.GetAtoms() if a.GetAtomicNum() == 0), None)
    for k, _ in CLASSES[1:-1]:
        for match in m.GetSubstructMatches(PATTS[k]):
            if att is not None and att.GetIdx() in match:
                return k
    return "other"


def site_relation(ctx):
    m = Chem.MolFromSmiles(ctx)
    d = [a.GetNeighbors()[0].GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 0]
    path = Chem.GetShortestPath(m, d[0], d[1])
    across = any(m.GetAtomWithIdx(i).GetSymbol() == "N" and not m.GetAtomWithIdx(i).GetIsAromatic()
                 and any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(m.GetAtomWithIdx(i)).GetSymbol() == "N"
                         for b in m.GetAtomWithIdx(i).GetBonds()) for i in path)
    return ("cross_ring" if across else "same_ring"), min(len(path) - 1, 6)


def features(row):
    corners = ast.literal_eval(row.note.split(" (A = B")[0])
    (a, b), (a2, _), (_, b2) = corners[0], corners[1], corners[2]
    c1 = "->".join(sorted((sub_class(a), sub_class(a2))))
    c2 = "->".join(sorted((sub_class(b), sub_class(b2))))
    rel, dist = site_relation(row.context)
    pair = "|".join(sorted((c1, c2)))
    return {f"pair={pair}": 1, f"rel={rel}": 1, f"dist={dist}": 1, f"pairrel={pair}@{rel}": 1}


def load_cycles():
    C = pd.read_csv(RESULTS / "cycle_candidates.csv", keep_default_na=False)
    C = C[C.design.isin(["distinct_two_site", "symmetric_3"]) & (C.E_abs_T2 != "")].copy()
    C["key"] = C.design + C.members.map(lambda s: "|".join(sorted(s.split(";"))))
    C = C.drop_duplicates("key")
    M = pd.read_csv(OUT / "measurements.csv", keep_default_na=False).set_index("meas_id")
    C["group"] = C.meas_ids.map(lambda s: ";".join(sorted({f"{M.loc[i, 'dataset']}:{M.loc[i, 'primary_ref'].split(' (')[0]}"
                                                           for i in s.split(";") if M.loc[i, 'property'] == 'E_abs'})))
    C["I"] = C.E_abs_T2.astype(float)
    C["feats"] = [features(r) for r in C.itertuples()]
    return C.reset_index(drop=True)


def ridge_fit_predict(Xtr, ytr, Xte, alpha):
    mu = ytr.mean()
    A = Xtr.T @ Xtr + alpha * np.eye(Xtr.shape[1])
    w = np.linalg.solve(A, Xtr.T @ (ytr - mu))
    return Xte @ w + mu


def evaluate(C, alphas=(0.3, 1.0, 3.0, 10.0)):
    vocab = sorted({k for f in C.feats for k in f})
    X = np.array([[f.get(k, 0) for k in vocab] for f in C.feats], float)
    y = C.I.values
    mols = [set(m.split(";")) for m in C.members]
    rows = []
    for g in sorted(C.group.unique()):
        te = np.where(C.group == g)[0]
        test_mols = set().union(*(mols[i] for i in te))
        tr = np.array([i for i in range(len(C)) if C.group[i] != g and not (mols[i] & test_mols)])
        dropped = sum(1 for i in range(len(C)) if C.group[i] != g and (mols[i] & test_mols))
        rec = dict(test_group=g, n_test=len(te), n_train=len(tr), n_train_dropped_shared_molecule=dropped,
                   MAE_additive_eV=float(np.mean(np.abs(y[te]))))
        if len(tr) >= 10:
            rec["MAE_train_mean_eV"] = float(np.mean(np.abs(y[te] - y[tr].mean())))
            for a in alphas:
                rec[f"MAE_ridge_a{a}_eV"] = float(np.mean(np.abs(y[te] - ridge_fit_predict(X[tr], y[tr], X[te], a))))
        rows.append(rec)
    return rows, vocab


def main():
    C = load_cycles()
    rows, vocab = evaluate(C)
    with (RESULTS / "optical_residual_cv.csv").open("w", newline="", encoding="utf-8") as f:
        fields = []
        for r in rows:
            fields += [k for k in r if k not in fields]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    n = sum(r["n_test"] for r in rows if "MAE_ridge_a1.0_eV" in r)
    pooled = {k: sum(r[k] * r["n_test"] for r in rows if "MAE_ridge_a1.0_eV" in r) / n
              for k in rows[0] if k.startswith("MAE")} if n else {}
    for k in [k for r in rows for k in r if k.startswith("MAE_ridge")]:
        pooled[k] = sum(r[k] * r["n_test"] for r in rows if k in r) / n
    by_scaffold = C.assign(absI=C.I.abs()).groupby("scaffold").absI.agg(["count", "mean"]).reset_index()
    return C, rows, pooled, by_scaffold, len(vocab)


if __name__ == "__main__":
    C, rows, pooled, by_scaffold, nfeat = main()
    print(f"{len(C)} cycles, {C.group.nunique()} source groups, {C.scaffold.nunique()} scaffolds, {nfeat} features")
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    print("pooled over evaluable folds:", {k: round(v, 4) for k, v in pooled.items()})
