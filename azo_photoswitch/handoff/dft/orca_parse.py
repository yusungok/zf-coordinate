"""Parse ORCA 6 outputs and store every labelled geometry as MLIP seed data.

The regular expressions were written without a real ORCA 6 output at hand. Smoke test S7 in PLAN_ko.md:
run them on the azobenzene smoke-test outputs and fix the patterns here (with a test) before production.

    python orca_parse.py summary  run1.out [run2.out ...]          -> one row per file (CSV on stdout)
    python orca_parse.py dataset  --out ../mlip/dataset/seed.extxyz --label 1-F --state S0 job.out
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

HARTREE_EV = 27.211386245988
BOHR_ANG = 0.529177210903
FORCE_EV_ANG = HARTREE_EV / BOHR_ANG  # Eh/bohr -> eV/Angstrom
Z2SYM = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 16: "S", 17: "Cl", 35: "Br"}

RX = {
    "final_energy": re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)"),
    "s2": re.compile(r"Expectation value of <S\*\*2>\s*:\s*(\d+\.\d+)"),
    # e.g. "STATE  1:  E=   0.034567 au      0.941 eV     7586.6 cm**-1 <S**2> =   0.153"
    "state": re.compile(r"STATE\s+(\d+):\s+E=\s+(-?\d+\.\d+)\s+au.*?<S\*\*2>\s*=\s*(\d+\.\d+)"),
    "freq": re.compile(r"^\s*\d+:\s+(-?\d+\.\d+)\s+cm\*\*-1", re.M),
    "dipole": re.compile(r"Magnitude \(Debye\)\s*:\s*(\d+\.\d+)"),
    "terminated": re.compile(r"\*\*\*\*ORCA TERMINATED NORMALLY\*\*\*\*"),
    "hurray": re.compile(r"HURRAY"),
}


def last(rx, text, cast=float):
    m = rx.findall(text)
    return cast(m[-1]) if m else None


def frequencies(text):
    """Frequencies of the LAST 'VIBRATIONAL FREQUENCIES' block, zeros (translation/rotation) removed."""
    k = text.rfind("VIBRATIONAL FREQUENCIES")
    if k < 0:
        return np.array([])
    block = text[k:text.find("NORMAL MODES", k) if text.find("NORMAL MODES", k) > 0 else None]
    f = np.array([float(x) for x in RX["freq"].findall(block)])
    return f[np.abs(f) > 1e-6]


def sf_states(text):
    """SF-TDA roots of the last TDDFT block: list of (root, excitation energy relative to the reference
    in Eh, <S^2>). Absolute state energy = reference (high-spin) SCF energy + excitation energy."""
    k = text.rfind("EXCITED STATES")
    seg = text[k:] if k >= 0 else text
    return [(int(a), float(b), float(c)) for a, b, c in RX["state"].findall(seg)]


def assign_s0_t1(states, n_lowest=3):
    """Axelrod SI S8.1: among the three lowest roots, the two with the lowest <S^2> are singlets; the lower of
    them is S0; the remaining one is the Ms=0 triplet. Points with <S^2>(S0) > 1 are flagged."""
    low = sorted(states, key=lambda s: s[1])[:n_lowest]
    if len(low) < 3:
        return None
    singlets = sorted(sorted(low, key=lambda s: s[2])[:2], key=lambda s: s[1])
    trip = [s for s in low if s not in singlets][0]
    s0 = singlets[0]
    return dict(S0_root=s0[0], S0_exc=s0[1], S0_s2=s0[2], T1_root=trip[0], T1_exc=trip[1], T1_s2=trip[2],
                S0_ok=s0[2] <= 1.0, T1_ok=2.0 <= trip[2] <= 2.4)


def read_engrad(path):
    """ORCA .engrad: natoms, energy (Eh), gradient (3N, Eh/bohr), then Z and coordinates (bohr)."""
    nums = [ln.strip() for ln in open(path) if ln.strip() and not ln.startswith("#")]
    n = int(nums[0])
    e = float(nums[1])
    g = np.array([float(x) for x in nums[2:2 + 3 * n]]).reshape(n, 3)
    tail = [ln.split() for ln in nums[2 + 3 * n:2 + 4 * n]]
    Z = [int(t[0]) for t in tail]
    X = np.array([[float(v) for v in t[1:4]] for t in tail]) * BOHR_ANG
    return dict(n=n, energy=e, gradient=g, Z=Z, symbols=[Z2SYM[z] for z in Z], xyz=X)


def summary(path):
    t = Path(path).read_text(errors="replace")
    f = frequencies(t)
    st = sf_states(t)
    row = dict(file=str(path), normal=bool(RX["terminated"].search(t)), opt_converged=bool(RX["hurray"].search(t)),
               E_final=last(RX["final_energy"], t), s2=last(RX["s2"], t), dipole_D=last(RX["dipole"], t),
               n_imag=int((f < 0).sum()), lowest_freq=float(f.min()) if f.size else None, n_sf_states=len(st))
    a = assign_s0_t1(st) if st else None
    if a:
        row.update(a)
        row["gap_T1_S0_kcal"] = (a["T1_exc"] - a["S0_exc"]) * HARTREE_EV * 23.0605478
    return row, f


def extxyz_frame(symbols, xyz, energy_eh, grad_eh_bohr, info: dict):
    """One extended-XYZ frame (energy in eV, forces in eV/A), readable by ASE and most MLIP codes."""
    F = -np.asarray(grad_eh_bohr) * FORCE_EV_ANG
    kv = " ".join(f'{k}="{v}"' if isinstance(v, str) else f"{k}={v}" for k, v in info.items())
    lines = [str(len(symbols)),
             f'Properties=species:S:1:pos:R:3:forces:R:3 energy={energy_eh * HARTREE_EV:.8f} {kv} pbc="F F F"']
    for s, x, fo in zip(symbols, xyz, F):
        lines.append(f"{s:2s} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f} {fo[0]:14.8f} {fo[1]:14.8f} {fo[2]:14.8f}")
    return "\n".join(lines) + "\n"


def mecp_forces(E_s0, E_t1, F_s0, F_t1, alpha_kcal=12.55):
    """Effective MECP forces F' = P Fbar + (1/alpha) dE dF (Axelrod SI Eq. S6-S10).
    Energies in kcal/mol, forces in kcal/mol/A (any consistent unit; alpha in the same energy unit)."""
    F_s0, F_t1 = np.asarray(F_s0, float), np.asarray(F_t1, float)
    dE = E_t1 - E_s0
    dF = (F_t1 - F_s0).ravel()
    Fbar = 0.5 * (F_t1 + F_s0).ravel()
    nn = dF @ dF
    PF = Fbar - (dF @ Fbar) / nn * dF if nn > 1e-12 else Fbar
    return (PF + dE / alpha_kcal * dF).reshape(F_s0.shape)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("summary")
    s.add_argument("files", nargs="+")
    d = sub.add_parser("dataset")
    d.add_argument("engrad")
    d.add_argument("--out", required=True)
    d.add_argument("--label", required=True)
    d.add_argument("--state", required=True, help="S0, T1, BS-S0, ...")
    d.add_argument("--level", default="L_SF")
    d.add_argument("--s2", type=float, default=float("nan"))
    a = ap.parse_args()
    if a.cmd == "summary":
        import csv
        rows = [summary(f)[0] for f in a.files]
        keys = sorted({k for r in rows for k in r})
        w = csv.DictWriter(sys.stdout, keys, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    else:
        g = read_engrad(a.engrad)
        info = dict(label=a.label, state=a.state, level=a.level, s2=a.s2, source=Path(a.engrad).name)
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        with open(a.out, "a", newline="\n") as f:
            f.write(extxyz_frame(g["symbols"], g["xyz"], g["energy"], g["gradient"], info))


if __name__ == "__main__":
    main()
