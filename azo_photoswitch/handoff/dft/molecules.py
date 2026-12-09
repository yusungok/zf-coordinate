"""Pilot molecule and cycle tables, built from the audited primary data (primary_audit.kuntze_corrected).

Writes handoff/dft/molecules.csv and handoff/dft/cycles.csv. Run from azo_photoswitch/:
    python handoff/dft/molecules.py
Stage tags: P = pilot (same-ring C04, pip, dma cycles), X = cross-ring extension, B = benchmark only.
"""
from __future__ import annotations

import sys
from math import log
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
AZO = HERE.parents[1]
sys.path.insert(0, str(AZO))

from primary_audit import kuntze_corrected  # noqa: E402

T25 = 298.15
R = 8.314462618
KB, H = 1.380649e-23, 6.62607015e-34

PILOT = ["1-F", "2-F", "1-pyr", "2-pyr1", "1-pip", "2-pip1", "1-dma", "2-dma1"]
CROSS = ["3-F", "3-pyr1", "3-pip1", "3-dma1"]
BENCH = [("azobenzene", "c1ccc(cc1)N=Nc1ccccc1"), ("dmeo-azobenzene", "COc1ccc(cc1)N=Nc1ccc(OC)cc1")]

# (cycle id, members in case_study order base, A, B, AB, stage, note)
CYCLES = [
    ("C04", ["2-F", "2-pyr1", "1-F", "1-pyr"], "P", "same ring, F->pyr x F->H"),
    ("same-ring pip", ["2-F", "2-pip1", "1-F", "1-pip"], "P", "same ring, F->pip x F->H"),
    ("same-ring dma", ["2-F", "2-dma1", "1-F", "1-dma"], "P", "same ring, F->dma x F->H"),
    ("cross-ring pyr", ["3-F", "3-pyr1", "1-F", "1-pyr"], "X", "amine on ring A, ring B ortho F vs H"),
    ("cross-ring pip", ["3-F", "3-pip1", "1-F", "1-pip"], "X", "amine on ring A, ring B ortho F vs H"),
    ("cross-ring dma", ["3-F", "3-dma1", "1-F", "1-dma"], "X", "amine on ring A, ring B ortho F vs H"),
]

# Eyring fits of the digitised Ahmed 2017 ESI Arrhenius plots (results/ahmed_arrhenius_refit.csv)
REFIT = AZO / "results" / "ahmed_arrhenius_refit.csv"


def dG_from_tau(tau_s, T=T25):
    """Eyring activation free energy from the lifetime tau = 1/k, kJ/mol."""
    return R * T * log(KB * T * tau_s / H) / 1e3


def build():
    K = kuntze_corrected()
    fit = pd.read_csv(REFIT).set_index("kuntze_label") if REFIT.exists() else pd.DataFrame()
    rows = []
    for stage, labels in (("P", PILOT), ("X", CROSS)):
        for lab in labels:
            r = K.loc[lab]
            f = fit.loc[lab] if lab in fit.index else None
            rows.append(dict(
                label=lab, stage=stage, smiles=r.smiles, inchikey=r.inchikey,
                R1=r.R1, R2=r.R2, R3=r.R3, R4=r.R4,
                tau_25C_s=r.tau_s, ln_k_25C=r.ln_k, dG_act_25C_kJ=dG_from_tau(r.tau_s),
                sd_ln_k_esi=r.sd_ln_k_esi, extrapolated_from_arrhenius=r.extrapolated, tau_source=r.tau_source,
                Ea_kJ=None if f is None else f.Ea_kJ_mol, dH_act_kJ=None if f is None else f.dH_act_kJ_mol,
                dS_act_J_molK=None if f is None else f.dS_act_J_mol_K,
                solvent="acetonitrile", lambda_listed_nm=r.lambda_nm_listed))
    for lab, smi in BENCH:
        rows.append(dict(label=lab, stage="B", smiles=smi, solvent="acetonitrile"))
    M = pd.DataFrame(rows)
    ln_k = M.set_index("label").ln_k_25C
    C = []
    for cid, mem, stage, note in CYCLES:
        I = ln_k[mem[0]] - ln_k[mem[1]] - ln_k[mem[2]] + ln_k[mem[3]]
        C.append(dict(cycle=cid, stage=stage, base=mem[0], A=mem[1], B=mem[2], AB=mem[3],
                      I_ln_k_exp=I, ddG_kJ_exp=-R * T25 * I / 1e3,
                      amine_effect_ring_H=ln_k[mem[3]] - ln_k[mem[2]],
                      amine_effect_ring_F=ln_k[mem[1]] - ln_k[mem[0]], note=note))
    return M, pd.DataFrame(C)


def main():
    M, C = build()
    M.to_csv(HERE / "molecules.csv", index=False, float_format="%.6g", lineterminator="\n")
    C.to_csv(HERE / "cycles.csv", index=False, float_format="%.6g", lineterminator="\n")
    return M, C


if __name__ == "__main__":
    M, C = main()
    pd.set_option("display.width", 200)
    print(M[["label", "stage", "tau_25C_s", "ln_k_25C", "dG_act_25C_kJ", "dS_act_J_molK"]].round(3).to_string())
    print(C.round(3).to_string())
