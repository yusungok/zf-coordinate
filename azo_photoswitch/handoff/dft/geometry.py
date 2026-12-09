"""Azo-core atom indices and geometric descriptors (CNNC, CNN, ring-azo twist, amine twist).

Indices are 0-based, which is also ORCA's convention in %geom Scan / Constraints blocks.
Atom order is fixed by RDKit Chem.AddHs(Chem.MolFromSmiles(smiles)); every xyz this package writes
keeps that order, so the indices stored in meta.json stay valid for all later jobs of a molecule.
"""
from __future__ import annotations

import numpy as np

AZO_SMARTS = "c-[NX2]=[NX2]-c"
AMINE_SMARTS = "c-[NX3;H0;!$(N=*);!$(N-[!#6])](-[CX4])-[CX4]"  # aryl N(sp3-C)(sp3-C): pyr, pip, dma


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = np.dot(v, w)
    y = np.dot(np.cross(b1n, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def angle(p0, p1, p2):
    a, b = p0 - p1, p2 - p1
    c = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))))


def core_indices(mol):
    """mol: RDKit Mol with explicit H. Returns dict of indices used by inputs and descriptors."""
    from rdkit import Chem
    hits = mol.GetSubstructMatches(Chem.MolFromSmarts(AZO_SMARTS))
    if len(hits) != 1:
        raise ValueError(f"expected one azo core, found {len(hits)}")
    ca, na, nb, cb = hits[0]

    def ortho(c_ipso, n_azo):
        return [n.GetIdx() for n in mol.GetAtomWithIdx(c_ipso).GetNeighbors()
                if n.GetIdx() != n_azo and n.GetIsAromatic()]

    out = dict(CNNC=[ca, na, nb, cb], CNN_a=[ca, na, nb], CNN_b=[na, nb, cb],
               ortho_a=ortho(ca, na), ortho_b=ortho(cb, nb), amines=[])
    for m in mol.GetSubstructMatches(Chem.MolFromSmarts(AMINE_SMARTS)):
        c_ar, n_am, c1, c2 = m
        ring_nb = [n.GetIdx() for n in mol.GetAtomWithIdx(c_ar).GetNeighbors()
                   if n.GetIsAromatic() and n.GetIdx() != c_ar]
        out["amines"].append(dict(c_aryl=c_ar, n=n_am, c_alpha=[c1, c2], c_ring_nb=ring_nb))
    return out


def descriptors(xyz, idx):
    """xyz: (N, 3) array in Angstrom; idx: output of core_indices (or meta.json)."""
    X = np.asarray(xyz, float)
    ca, na, nb, cb = idx["CNNC"]
    d = dict(CNNC=dihedral(*X[[ca, na, nb, cb]]), CNN_a=angle(*X[[ca, na, nb]]), CNN_b=angle(*X[[na, nb, cb]]))
    # ring-azo twist (Kuntze omega_CCNN): smallest |C_ortho-C_ipso-N=N| folded to [0, 90]
    for side, c, n1, n2, orth in (("a", ca, na, nb, idx["ortho_a"]), ("b", cb, nb, na, idx["ortho_b"])):
        vals = [abs(dihedral(*X[[o, c, n1, n2]])) for o in orth]
        d[f"omega_CCNN_{side}"] = min(min(v, 180 - v) for v in vals) if vals else np.nan
    for k, am in enumerate(idx.get("amines", [])):
        # out-of-plane twist of the amine: C_ring-C_aryl-N-C_alpha folded to [0, 90], mean over the two alpha C
        vals = []
        for ca_ in am["c_alpha"]:
            v = [abs(dihedral(*X[[r, am["c_aryl"], am["n"], ca_]])) for r in am["c_ring_nb"]]
            vals.append(min(min(x, 180 - x) for x in v))
        d[f"amine{k}_twist"] = float(np.mean(vals))
        # pyramidalisation: sum of the three angles at N (360 = planar)
        nbrs = [am["c_aryl"], *am["c_alpha"]]
        d[f"amine{k}_angle_sum"] = sum(angle(X[nbrs[i]], X[am["n"]], X[nbrs[j]]) for i, j in ((0, 1), (0, 2), (1, 2)))
    return d


def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    sym, xyz = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        sym.append(p[0])
        xyz.append([float(v) for v in p[1:4]])
    return sym, np.array(xyz)


def write_xyz(path, symbols, xyz, comment=""):
    with open(path, "w", newline="\n") as f:
        f.write(f"{len(symbols)}\n{comment}\n")
        for s, (x, y, z) in zip(symbols, xyz):
            f.write(f"{s:2s} {x:14.8f} {y:14.8f} {z:14.8f}\n")
