"""Corner rates, pathway classes and DFT interaction terms against experiment.

Input: channels.csv, one row per (label, channel), filled on the office machine from ORCA results:
    label, channel, dG_kJ, method, note
  channel in {S0_rot, S0_inv_a, S0_inv_b, ISC}; dG_kJ = free energy (cis ensemble -> TS or MECP) at 298.15 K.
  For ISC, dG is the crossing free energy dG_X with the thermal terms of the rotational TS (Axelrod SI S3.6).
Optional: rotation.csv with label, s2_bs, gap_T1_S0_kcal, crossings_both_sides (pathway class).

    python analyze.py channels.csv [--rotation rotation.csv] [--out pilot_dft_cycles.csv]

Writes per-cycle I_dft for the reference settings and for the pre-registered sensitivity grid
(t_ISC 4.2/5.0/5.8 ps; ISC shift 0 or -1.5 kcal/mol), plus the "ISC-only" counterfactual in which every
corner is forced onto the ISC channel (the assumption of the Axelrod screening). The difference
I_dft - I_isc_only is the part of the interaction carried by channel switching.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from rates import KCAL, T_ISC_PS, T_ISC_RANGE_PS, classify_rotation, corner_rates, cycle_I, isc_ln_k

HERE = Path(__file__).resolve().parent


def corner_table(ch: pd.DataFrame, t_isc_ps=T_ISC_PS, isc_shift_kJ=0.0, T=298.15):
    rows = []
    for lab, g in ch.groupby("label"):
        dG = dict(zip(g.channel, g.dG_kJ))
        r = corner_rates(dG, T, t_isc_ps, isc_shift_kJ)
        isc = dG.get("ISC", np.nan)
        rows.append(dict(label=lab, ln_k=r["ln_k"], dominant=r["dominant"],
                         ln_k_isc_only=float(isc_ln_k(isc + isc_shift_kJ, T, t_isc_ps)) if np.isfinite(isc) else np.nan,
                         **{f"ln_k_{k}": v for k, v in r["channels"].items()}))
    return pd.DataFrame(rows).set_index("label")


def cycles_vs_exp(ch, cycles, rotation=None):
    out = []
    for t_isc in (T_ISC_RANGE_PS[0], T_ISC_PS, T_ISC_RANGE_PS[1]):
        for shift_kcal in (0.0, -1.5):
            C = corner_table(ch, t_isc, shift_kcal * KCAL)
            for c in cycles.itertuples():
                mem = [c.base, c.A, c.B, c.AB]
                if not all(m in C.index for m in mem):
                    continue
                rec = dict(cycle=c.cycle, t_isc_ps=t_isc, isc_shift_kcal=shift_kcal, I_ln_k_exp=c.I_ln_k_exp,
                           I_ln_k_dft=cycle_I(C.ln_k, mem), I_ln_k_isc_only=cycle_I(C.ln_k_isc_only, mem),
                           dominant=";".join(f"{m}:{C.loc[m, 'dominant']}" for m in mem))
                rec["I_switch_part"] = rec["I_ln_k_dft"] - rec["I_ln_k_isc_only"]
                rec["sign_ok"] = bool(np.sign(rec["I_ln_k_dft"]) == np.sign(rec["I_ln_k_exp"]))
                out.append(rec)
    D = pd.DataFrame(out)
    if rotation is not None and len(rotation):
        cls = {r.label: classify_rotation(r.s2_bs, r.gap_T1_S0_kcal, bool(r.crossings_both_sides))
               for r in rotation.itertuples()}
        D["rotation_classes"] = [";".join(f"{m}:{cls.get(m, 'n/a')}" for m in
                                          cycles.set_index("cycle").loc[cy, ["base", "A", "B", "AB"]])
                                 for cy in D.cycle]
    return D


def gate_G2(D):
    """Pre-registered G2 (PLAN_ko.md section 4), reference settings only:
    sign of I correct for C04 and same-ring dma, and |I(pip)| < min(|I(C04)|, |I(dma)|)."""
    ref = D[(D.t_isc_ps == T_ISC_PS) & (D.isc_shift_kcal == 0.0)].set_index("cycle")
    need = ["C04", "same-ring dma", "same-ring pip"]
    if not all(n in ref.index for n in need):
        return None
    sign = bool(ref.loc["C04", "sign_ok"] and ref.loc["same-ring dma", "sign_ok"])
    order = abs(ref.loc["same-ring pip", "I_ln_k_dft"]) < min(abs(ref.loc["C04", "I_ln_k_dft"]),
                                                               abs(ref.loc["same-ring dma", "I_ln_k_dft"]))
    return dict(sign=sign, pip_smallest=bool(order), passed=bool(sign and order))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("channels")
    ap.add_argument("--rotation")
    ap.add_argument("--out", default=str(HERE / "pilot_dft_cycles.csv"))
    a = ap.parse_args()
    ch = pd.read_csv(a.channels)
    cycles = pd.read_csv(HERE / "cycles.csv")
    rot = pd.read_csv(a.rotation) if a.rotation else None
    D = cycles_vs_exp(ch, cycles, rot)
    D.to_csv(a.out, index=False, float_format="%.4f", lineterminator="\n")
    pd.set_option("display.width", 220)
    print(D.round(3).to_string())
    print("G2:", gate_G2(D))


if __name__ == "__main__":
    main()
