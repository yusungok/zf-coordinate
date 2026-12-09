"""Seed geometries (RDKit) and ORCA 6 inputs for the pilot.

    python make_inputs.py seeds  [--labels 1-F 2-F ...] [--nconf 10]
    python make_inputs.py inputs --job opt_gs --xyz jobs/1-F/cis/seed_00.xyz [--nprocs 12 --maxcore 3000]

Seeds: ETKDG conformers with the CNNC dihedral forced to 180 (trans) or 5 (cis), MMFF-relaxed with that
dihedral restrained, pruned by heavy-atom RMSD. They are only starting points for CREST (GFN2-xTB, ALPB
acetonitrile) on the office machine; see env/SETUP_WSL.md.

ORCA syntax below was written WITHOUT access to ORCA. Every job type is listed in PLAN_ko.md as a smoke
test (S1-S7) to be run on azobenzene before production. Fix the template here, not in generated files.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from geometry import core_indices, descriptors, read_xyz, write_xyz

HERE = Path(__file__).resolve().parent
JOBS = HERE / "jobs"

# Levels of theory. L_SF follows Axelrod 2023 (SF-TDDFT BHHLYP/6-31G*, D3BJ, C-PCM) so that labels stay
# compatible with their pretrained models; solvent is acetonitrile to match the experiments
# (Axelrod used water; for C-PCM the dielectric factor differs by ~2 %, see PLAN_ko.md).
LEVELS = {
    "L_GS": "B3LYP D3BJ def2-SVP CPCM(Acetonitrile) TightSCF",
    "L_SF": "UKS BHANDHLYP D3BJ 6-31G* CPCM(Acetonitrile) TightSCF",
    "L_SP": "B3LYP D3BJ def2-TZVP CPCM(Acetonitrile) TightSCF",
}

HEAD = "! {level} {keywords}\n%pal nprocs {nprocs} end\n%maxcore {maxcore}\n"

TEMPLATES = {
    # closed-shell minimum (cis or trans) + frequencies
    "opt_gs": HEAD + "* xyzfile {charge} 1 {xyz}\n",
    # SF-TDA from the high-spin triplet reference: S0, T1(Ms=0), S1 appear as spin-flip roots.
    # Identify S0 as the lowest-<S^2> root among the three lowest (Axelrod SI S8.1); then rerun with IRoot.
    "sf_sp": HEAD + "%tddft\n  SF true\n  TDA true\n  NRoots 4\n  IRoot {iroot}\nend\n* xyzfile {charge} 3 {xyz}\n",
    # broken-symmetry UKS singlet: ORCA converges the high-spin (Ms=1) state first, then flips one spin
    "bs_sp": HEAD + "%scf\n  BrokenSym 1,1\n  STABPerform true\nend\n* xyzfile {charge} 3 {xyz}\n",
    # relaxed rotation scan cis -> trans, CNN angles restrained at 122 deg to stop collapse into inversion
    # (Axelrod SI S3.1). BS-UKS so that the diradicaloid region is not forced closed-shell.
    "scan_rot_bs": HEAD + "%scf\n  BrokenSym 1,1\nend\n%geom\n  Scan\n    D {CNNC} = {start}, {stop}, {npts}\n  end\n"
                   "  Constraints\n    {{ A {CNN_a} 122.0 C }}\n    {{ A {CNN_b} 122.0 C }}\n  end\nend\n"
                   "* xyzfile {charge} 3 {xyz}\n",
    # relaxed inversion scan of one CNN angle up to 179.5 deg (180 has an undefined Cartesian derivative)
    "scan_inv": HEAD + "%geom\n  Scan\n    A {CNN} = {start}, 179.5, {npts}\n  end\nend\n* xyzfile {charge} 1 {xyz}\n",
    "optts_inv": HEAD + "%geom\n  Calc_Hess true\n  Recalc_Hess 10\nend\n* xyzfile {charge} 1 {xyz}\n",
    # S0/T1 MECP with ORCA's SurfCrossOpt: surface 1 = input multiplicity, surface 2 = %mecp Mult.
    # Whether a broken-symmetry singlet can be surface 1 is NOT verified (smoke test S6); fallback is
    # mecp_forces() in this package driven from ASE with SF-TDA gradients (Axelrod SI Eq. S6-S10).
    "mecp": HEAD + "%mecp\n  Mult 3\nend\n%scf\n  BrokenSym 1,1\nend\n* xyzfile {charge} 1 {xyz}\n",
    "irc": HEAD + "%irc\n  MaxIter 60\n  InitHess read\n  Hess_Filename \"{hess}\"\nend\n* xyzfile {charge} 1 {xyz}\n",
}

KEYWORDS = {
    "opt_gs": ("L_GS", "Opt Freq"),
    "sf_sp": ("L_SF", "EnGrad"),
    "bs_sp": ("L_GS", "UKS EnGrad"),
    "scan_rot_bs": ("L_GS", "UKS Opt"),
    "scan_inv": ("L_GS", "Opt"),
    "optts_inv": ("L_GS", "OptTS Freq"),
    "mecp": ("L_GS", "UKS SurfCrossOpt"),
    "irc": ("L_GS", "IRC"),
}


def seeds(labels=None, nconf=10, rms=0.3, seed=7):
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms
    from rdkit.Chem.rdMolAlign import GetBestRMS

    M = pd.read_csv(HERE / "molecules.csv")
    if labels:
        M = M[M.label.isin(labels)]
    for r in M.itertuples():
        mol = Chem.AddHs(Chem.MolFromSmiles(r.smiles))
        idx = core_indices(mol)
        for iso, target in (("trans", 180.0), ("cis", 5.0)):
            out = JOBS / r.label / iso
            out.mkdir(parents=True, exist_ok=True)
            cids = AllChem.EmbedMultipleConfs(mol, numConfs=4 * nconf, randomSeed=seed)
            props = AllChem.MMFFGetMoleculeProperties(mol)
            kept, energies = [], []
            for cid in cids:
                conf = mol.GetConformer(cid)
                rdMolTransforms.SetDihedralDeg(conf, *idx["CNNC"], target)
                ff = AllChem.MMFFGetMoleculeForceField(mol, props, confId=cid)
                ff.MMFFAddTorsionConstraint(*idx["CNNC"], False, target - 2, target + 2, 1e4)
                ff.Minimize(maxIts=2000)
                e = ff.CalcEnergy()
                heavy = Chem.RemoveHs(mol)
                if all(GetBestRMS(heavy, heavy, k, cid) > rms for k in kept):
                    kept.append(cid)
                    energies.append(e)
            order = np.argsort(energies)[:nconf]
            sym = [a.GetSymbol() for a in mol.GetAtoms()]
            for n, o in enumerate(order):
                cid = kept[o]
                X = mol.GetConformer(cid).GetPositions()
                d = descriptors(X, idx)
                write_xyz(out / f"seed_{n:02d}.xyz", sym, X,
                          f"{r.label} {iso} MMFF {energies[o]:.2f} kcal/mol CNNC {d['CNNC']:.1f}")
            meta = dict(label=r.label, isomer=iso, smiles=r.smiles, charge=0, indices=idx, n_seeds=len(order))
            with open(out / "meta.json", "w", newline="\n") as f:
                f.write(json.dumps(meta, indent=1) + "\n")
            print(r.label, iso, len(order), "seeds")


def render(job, xyz, nprocs=12, maxcore=3000, charge=0, iroot=1, start=None, stop=None, npts=17,
           cnn="a", hess=None, idx=None):
    lvl, kw = KEYWORDS[job]
    if idx is None:
        meta = json.loads((Path(xyz).parent / "meta.json").read_text())
        idx = meta["indices"]
    fields = dict(level=LEVELS[lvl], keywords=kw, nprocs=nprocs, maxcore=maxcore, charge=charge,
                  xyz=Path(xyz).name, iroot=iroot, npts=npts, hess=hess or "",
                  CNNC=" ".join(map(str, idx["CNNC"])), CNN_a=" ".join(map(str, idx["CNN_a"])),
                  CNN_b=" ".join(map(str, idx["CNN_b"])), CNN=" ".join(map(str, idx[f"CNN_{cnn}"])))
    if job == "scan_rot_bs":
        fields.update(start=10.0 if start is None else start, stop=170.0 if stop is None else stop)
    if job == "scan_inv":
        fields.update(start=120.0 if start is None else start)
    return TEMPLATES[job].format(**fields)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("seeds")
    s.add_argument("--labels", nargs="*")
    s.add_argument("--nconf", type=int, default=10)
    i = sub.add_parser("inputs")
    i.add_argument("--job", choices=sorted(TEMPLATES), required=True)
    i.add_argument("--xyz", required=True)
    i.add_argument("--nprocs", type=int, default=12)
    i.add_argument("--maxcore", type=int, default=3000)
    i.add_argument("--iroot", type=int, default=1)
    i.add_argument("--cnn", choices=["a", "b"], default="a")
    i.add_argument("--hess")
    i.add_argument("--out")
    a = ap.parse_args()
    if a.cmd == "seeds":
        seeds(a.labels, a.nconf)
    else:
        txt = render(a.job, a.xyz, a.nprocs, a.maxcore, iroot=a.iroot, cnn=a.cnn, hess=a.hess)
        out = Path(a.out) if a.out else Path(a.xyz).with_name(f"{a.job}.inp")
        with open(out, "w", newline="\n") as f:
            f.write(txt)
        print(out)


if __name__ == "__main__":
    main()
