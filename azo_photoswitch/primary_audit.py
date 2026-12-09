"""Session 2b: recompute the candidate cycles from the primary tables the user supplied
(data/primary/*.csv, transcribed from the articles) and compare them with the curated rows.

Session 2c adds Ahmed et al. 2017 Table 1 (and, later, its ESI: ± definition and measurement route) (the original of the Kuntze footnote-f rows) and Knie et al. 2014
Tables 1/4 (the original of the Griffiths 'MeCN at 60C' rows used by C05/C06).

Outputs
  results/primary_corner_audit.csv   every corner of C02-C07: primary value vs curated value
  results/primary_cycles.csv         all two-site cycles that close inside one primary source (T1)
  results/kuntze_vs_ahmed.csv        Kuntze 2022 Table 2 footnote-f rows against their original (Ahmed 2017 Table 1)
  results/averdunk_replicates.csv    C01 from the three replicates, with the ± definition reproduced
  results/source_verdicts_session2b.csv
"""
import csv
from math import log, sqrt

import numpy as np
import pandas as pd
from rdkit import Chem
from scipy import stats

from azo_map import map_azo
from match_cycles import RESULTS
from normalize_sources import HC, OUT, ROOT

PRIMARY = ROOT / "data/primary"
SEC = {"s": 1.0, "min": 60.0, "h": 3600.0, "d": 86400.0}
AMINE = {"H": "[H]", "F": "F", "pyr": "N9CCCC9", "pip": "N9CCCCC9", "dma": "N(C)C", "mor": "N9CCOCC9"}
TOL_ABS_EV = 0.02
Z90 = 1.6448536269514722


def parse_time(s):
    """'42 h' / '5h' / '0.4 s' -> (seconds, half-width of the last printed digit in seconds)."""
    s = s.strip().replace(" ", "")
    unit = next(u for u in ("min", "s", "h", "d") if s.endswith(u))
    num = s[: -len(unit)]
    dec = len(num.split(".")[1]) if "." in num else 0
    return float(num) * SEC[unit], 0.5 * 10 ** (-dec) * SEC[unit]


def sub(x):
    return "" if x == "H" else f"({AMINE[x]})"


def kuntze_smiles(r1, r2, r3, r4):
    """4,4'-dimethoxyazobenzene; R1/R2 ortho on ring A, R3/R4 ortho on ring B (Scheme 1)."""
    return f"COc1cc{sub(r2)}c(c{sub(r1)}c1)N=Nc1c{sub(r3)}cc(OC)cc1{sub(r4)}"


def gaur_smiles(het, amine, ortho2):
    ring = {"N-methylpyrrole": "c1cccn1C", "3,5-dimethylisoxazole": "c1c(C)noc1C"}[het]
    return f"c1({AMINE[amine]})cccc{sub(ortho2)}c1N=N{ring}"


def load_kuntze():
    K = pd.read_csv(PRIMARY / "kuntze2022_table2.csv", keep_default_na=False)
    K["smiles"] = [kuntze_smiles(r.R1, r.R2, r.R3, r.R4) for r in K.itertuples()]
    K["inchikey"] = [map_azo(s)["inchikey"] for s in K.smiles]
    K["lambda1_nm"] = K.lambda_nm_listed.map(lambda s: float(s.split("/")[0]))
    K["lambda_last_nm"] = K.lambda_nm_listed.map(lambda s: float(s.split("/")[-1]))
    t = K.tau_reported.map(parse_time)
    K["tau_s"], K["tau_halfwidth_s"] = [x[0] for x in t], [x[1] for x in t]
    K["ln_k"] = -np.log(K.tau_s)  # tau = 1/k (Table 2 footnote c)
    K["sd_ln_k_rounding"] = K.tau_halfwidth_s / K.tau_s / sqrt(3)
    return K.set_index("compound")


def load_ahmed():
    """Ahmed 2017 Table 1: MeCN, tau = cis lifetime at 25 °C; footnote a = Arrhenius from 50/60/70 °C,
    b = solvent evaporation enlarged the error. The ± is not defined in the main text (treated as 1 sd)."""
    A = pd.read_csv(PRIMARY / "ahmed2017_table1.csv", keep_default_na=False, dtype={"ahmed_compound": str})
    A["smiles"] = [kuntze_smiles(r.R1, r.R2, r.R3, r.R4) for r in A.itertuples()]
    A["inchikey"] = [map_azo(sm)["inchikey"] for sm in A.smiles]
    A["tau_s"] = A.tau_value * A.tau_unit.map(SEC)
    A["tau_reported"] = [f"{r.tau_value:g} ± {r.tau_pm:g} {r.tau_unit}" for r in A.itertuples()]
    A["sd_ln_k_reported"] = A.tau_pm / A.tau_value
    return A.set_index("kuntze_label")


def load_ahmed_esi():
    """Ahmed 2017 ESI section 7 and Figs. S22-S35: unrounded tau, the ± definition and the measurement route.
    Arrhenius compounds: ± = (max - min)/2 of the extrapolated tau over the Arrhenius error limits (confidence level
    not stated; one fit per temperature, no replicates). Direct compounds: ± = standard error of one exponential fit."""
    E = pd.read_csv(PRIMARY / "ahmed2017_esi.csv", keep_default_na=False, dtype={"ahmed_compound": str})
    E["tau_esi_s"] = E.tau_esi_value * E.tau_esi_unit.map(SEC)
    E["pm_esi_s"] = E.tau_esi_pm * E.tau_esi_unit.map(SEC)
    E["sd_ln_k_esi"] = E.tau_esi_pm / E.tau_esi_value
    E["extrapolated"] = E.method.str.startswith("Arrhenius")
    return E.set_index("kuntze_label")


def ahmed_esi_check(A=None, E=None):
    """Printed Table 1 against the ESI figures: tau agrees to the printed digit, and every printed ± is the ESI ±
    rounded up (never down)."""
    A = load_ahmed() if A is None else A
    E = load_ahmed_esi() if E is None else E
    rows = []
    for lab in A.index:
        unit = SEC[A.loc[lab, "tau_unit"]]
        dec = len(f"{A.loc[lab, 'tau_value']:g}".split(".")[1]) if "." in f"{A.loc[lab, 'tau_value']:g}" else 0
        rows.append(dict(kuntze_label=lab, ahmed_compound=A.loc[lab, "ahmed_compound"], method=E.loc[lab, "method"],
                         temperatures_C=E.loc[lab, "temperatures_C"], printed=A.loc[lab, "tau_reported"],
                         esi_tau_s=E.loc[lab, "tau_esi_s"], esi_pm_s=E.loc[lab, "pm_esi_s"],
                         tau_within_last_digit=abs(A.loc[lab, "tau_s"] - E.loc[lab, "tau_esi_s"]) <= 10 ** (-dec) * unit + 1e-9,
                         printed_pm_over_esi_pm=A.loc[lab, "tau_pm"] * unit / E.loc[lab, "pm_esi_s"],
                         table1_footnote_a=("a" in A.loc[lab, "footnote"].split(";")),
                         pm_definition=E.loc[lab, "pm_definition"], note=E.loc[lab, "note"]))
    return rows


def kuntze_corrected(K=None, A=None):
    """Kuntze Table 2 with every footnote-f row replaced by its original in Ahmed 2017 (lambda list, tau, ±).
    Rows printed only in Kuntze keep the Kuntze values and carry no reported uncertainty."""
    K = load_kuntze() if K is None else K
    A = load_ahmed() if A is None else A
    C = K.copy()
    C["tau_source"] = "Kuntze 2022 Table 2"
    C["sd_ln_k_reported"] = np.nan
    for lab in A.index:
        assert C.loc[lab, "inchikey"] == A.loc[lab, "inchikey"], lab
        lam = A.loc[lab, "lambda_nm_listed"]
        C.loc[lab, ["lambda_nm_listed", "tau_reported", "tau_source"]] = [lam, A.loc[lab, "tau_reported"],
                                                                         f"Ahmed 2017 Table 1 cpd {A.loc[lab, 'ahmed_compound']}"]
        C.loc[lab, ["lambda1_nm", "lambda_last_nm", "tau_s", "sd_ln_k_reported"]] = [
            float(lam.split("/")[0]), float(lam.split("/")[-1]), A.loc[lab, "tau_s"], A.loc[lab, "sd_ln_k_reported"]]
        dec = len(f"{A.loc[lab, 'tau_value']:g}".split(".")[1]) if "." in f"{A.loc[lab, 'tau_value']:g}" else 0
        C.loc[lab, "tau_halfwidth_s"] = 0.5 * 10 ** (-dec) * SEC[A.loc[lab, "tau_unit"]]
    E = load_ahmed_esi()
    C["sd_ln_k_esi"] = np.nan
    C["extrapolated"] = ""
    for lab in E.index:
        C.loc[lab, "sd_ln_k_esi"] = E.loc[lab, "sd_ln_k_esi"]
        C.loc[lab, "extrapolated"] = "yes" if E.loc[lab, "extrapolated"] else "no"
    C["ln_k"] = -np.log(C.tau_s)
    C["sd_ln_k_rounding"] = C.tau_halfwidth_s / C.tau_s / sqrt(3)
    return C


def kuntze_vs_ahmed(K, A):
    rows = []
    for lab in A.index:
        tk, ta = K.loc[lab, "tau_s"], A.loc[lab, "tau_s"]
        lk, la = K.loc[lab, "lambda_nm_listed"], A.loc[lab, "lambda_nm_listed"]
        same_tau = abs(log(tk / ta)) < log(1.06)
        swap = [o for o in A.index if o != lab and abs(log(tk / A.loc[o, "tau_s"])) < log(1.06)]
        rows.append(dict(kuntze_label=lab, ahmed_compound=A.loc[lab, "ahmed_compound"], kuntze_tau=K.loc[lab, "tau_reported"],
                         ahmed_tau=A.loc[lab, "tau_reported"], tau_ratio_kuntze_over_ahmed=tk / ta, tau_agrees=same_tau,
                         kuntze_tau_equals_ahmed_of=";".join(swap) if not same_tau else "",
                         kuntze_lambda=lk, ahmed_lambda=la,
                         lambda1_agrees=float(lk.split("/")[0]) == float(la.split("/")[0])))
    return rows


def load_knie():
    """Knie 2014: Table 1 lambda (MeCN, 25 °C) and Table 4 experimental t1/2 (MeCN, 60 °C, integer h, no ±)."""
    N = pd.read_csv(PRIMARY / "knie2014_tables.csv")
    N["inchikey"] = [map_azo(sm)["inchikey"] for sm in N.smiles]
    N["t_half_s"] = N.t_half_exptl_h_60C * 3600.0
    N["ln_k"] = np.log(np.log(2) / N.t_half_s)
    N["sd_ln_k_rounding"] = 0.5 / N.t_half_exptl_h_60C / sqrt(3)
    N["lambda1_nm"] = N.lambda_pipi_E_nm.astype(float)
    N["lambda_last_nm"] = N.lambda_npi_E_nm.astype(float)
    return N.set_index("compound")


def load_gaur():
    G = pd.read_csv(PRIMARY / "gaur2022_table1.csv", keep_default_na=False)
    G["smiles"] = [gaur_smiles(r.heterocycle, r.amine, r.ortho2) for r in G.itertuples()]
    G["inchikey"] = [map_azo(s)["inchikey"] for s in G.smiles]
    t = G.t_half_reported.map(parse_time)
    G["t_half_s"], G["t_halfwidth_s"] = [x[0] for x in t], [x[1] for x in t]
    G["ln_k"] = np.log(np.log(2) / G.t_half_s)
    G["ln_k_from_k_column"] = np.log(G["k_1e-4_per_min"].astype(float) * 1e-4 / 60.0)
    G["sd_ln_k_rounding"] = G.t_halfwidth_s / G.t_half_s / sqrt(3)
    return G.set_index("compound")


def cycle(T, members, coeffs, lam_col):
    lams = [T.loc[m, lam_col] for m in members]
    I_abs = sum(c * HC / l for c, l in zip(coeffs, lams))
    sd_nm = sqrt(sum((c * HC / l ** 2) ** 2 for c, l in zip(coeffs, lams)))
    I_lnk = sum(c * T.loc[m, "ln_k"] for c, m in zip(coeffs, members))
    sd_round = sqrt(sum((c * T.loc[m, "sd_ln_k_rounding"]) ** 2 for c, m in zip(coeffs, members)))
    out = dict(I_abs_eV=I_abs, sd_I_abs_per_nm=sd_nm, upper90_I_abs_at_rounding=abs(I_abs) + Z90 * sd_nm / sqrt(12),
               I_ln_k=I_lnk, sd_I_ln_k_rounding=sd_round)
    if "sd_ln_k_reported" in T:
        rep = [T.loc[m, "sd_ln_k_reported"] for m in members]
        out["n_corners_with_pm"] = int(sum(np.isfinite(rep)))
        # linear propagation, ± read as 1 sd; only over corners that print a ±
        out["sd_I_ln_k_reported_pm"] = sqrt(sum((c * r) ** 2 for c, r in zip(coeffs, rep) if np.isfinite(r)))
    if "sd_ln_k_esi" in T:
        esi = [T.loc[m, "sd_ln_k_esi"] for m in members]
        out["sd_I_ln_k_esi_pm"] = sqrt(sum((c * r) ** 2 for c, r in zip(coeffs, esi) if np.isfinite(r)))
        out["n_corners_extrapolated_ahmed"] = int(sum(T.loc[m, "extrapolated"] == "yes" for m in members))
    return out


# two-site designs that close inside Kuntze Table 2 (site 1 = R1: F -> amine; site 2 = R2 or R3: F -> H or F -> amine)
def kuntze_designs():
    out = []
    for x in ("pyr", "pip", "dma"):
        out.append((f"same-ring F->{x} x F->H", ["2-F", f"2-{x}1", "1-F", f"1-{x}"], [1, -1, -1, 1]))
        out.append((f"cross-ring F->{x} x F->H", ["3-F", f"3-{x}1", "1-F", f"1-{x}"], [1, -1, -1, 1]))
    for x, ring in (("pip", "2"), ("dma", "2"), ("pyr", "3"), ("pip", "3")):
        name = "same-ring" if ring == "2" else "cross-ring"
        out.append((f"{name} symmetric F->{x} x F->{x}", [f"{ring}-F", f"{ring}-{x}1", f"{ring}-{x}2"], [1, -2, 1]))
    return out


KNIE_DESIGNS = [("C05: H->ester (F ring) x H->ester (H ring), F2 series", ["F2-asym", "F2-ester-1", "F2-ester-2", "F2-diester"],
                 [1, -1, -1, 1]),
                ("C06: symmetric H->ester x H->ester, F4 series", ["F4", "F4-ester", "F4-diester"], [1, -2, 1])]

GAUR_DESIGNS = [("C07 pyrrole: F->H x pyr->pip", ["3c", "3a", "3d", "3b"], [1, -1, -1, 1]),
                ("isoxazole: H->F x pip->mor", ["1b", "1c", "1e", "1f"], [1, -1, -1, 1])]

# session-1 candidates mapped onto primary compounds; curated rows from the 2025 table
CANDIDATE_MAP = {
    "C02": ("kuntze", ["3-F", "3-pyr1", "1-F", "1-pyr"], ["B119", "B050", "B539", "B532"]),
    "C03": ("kuntze", ["3-pyr1", None, "1-F", "1-pip"], ["B050", "B052", "B539", "B540"]),
    "C04": ("kuntze", ["2-F", "2-pyr1", "1-F", "1-pyr"], ["B250", "B046", "B539", "B532"]),
    "C05": ("knie", ["F2-asym", "F2-ester-1", "F2-ester-2", "F2-diester"], ["G031", "G040", "G036", "G039"]),
    "C06": ("knie", ["F4", "F4-ester", None, "F4-diester"], ["G032", "G038", None, "G037"]),
    "C07": ("gaur", ["3c", "3a", "3d", "3b"], ["B044", "B054", "B061", "B064"]),
}


def curated():
    M = pd.read_csv(OUT / "measurements.csv", keep_default_na=False)
    M["row"] = M.meas_id.str.split(":").str[0]
    return M


def corner_audit(K, G, N):
    """K = Kuntze table corrected with Ahmed 2017 (kuntze_corrected), G = Gaur, N = Knie."""
    M = curated()
    rows = []
    for cid, (src, prim, cur) in CANDIDATE_MAP.items():
        T = {"kuntze": K, "gaur": G, "knie": N}[src]
        for name, p, b in zip(("base", "A", "B", "AB"), prim, cur):
            if b is None:  # symmetric 3-structure cycle: B coincides with A
                continue
            mb = M[M.row == b]
            ik_b = mb.inchikey.iloc[0]
            if src == "knie":
                t_b = log(2) / float(mb[mb.meas_id.str.endswith(":k")].value_orig.iloc[0])
                lam_b = float(mb[mb.meas_id.str.endswith(":E_pipi")].value_orig.iloc[0])
            else:
                t_b = float(mb[mb.meas_id.str.endswith(":t12")].value_orig.iloc[0])
                lam_b = float(mb[mb.meas_id.str.endswith(":lambda")].value_orig.iloc[0])
            rec = dict(cycle=cid, corner=name, curated_row=b, curated_smiles=mb.smiles_raw.iloc[0],
                       curated_lambda_nm=lam_b, curated_t12_s=t_b)
            if p is None:
                same = [c for c in T.index if T.loc[c, "inchikey"] == ik_b]
                rec.update(primary_compound="none with this structure",
                           note="curated SMILES (2-pyrrolidinyl/2'-piperidinyl) has no counterpart in Ahmed 2017 or Kuntze "
                                "2022; its values (488 nm, 1.2 s) are those of 3-pyr2 = Ahmed 7 (2,2'-dipyrrolidinyl)"
                           if not same else "")
            else:
                q = {"kuntze": "tau_s", "gaur": "t_half_s", "knie": "t_half_s"}[src]
                lam = float(T.loc[p, "lambda1_nm_E"]) if src == "gaur" else T.loc[p, "lambda1_nm"]
                val = {"kuntze": lambda: T.loc[p, "tau_reported"], "gaur": lambda: T.loc[p, "t_half_reported"],
                       "knie": lambda: f"{T.loc[p, 't_half_exptl_h_60C']} h (60 °C)"}[src]()
                rec.update(primary_compound=p, structure_match=T.loc[p, "inchikey"] == ik_b, primary_lambda_nm=lam,
                           primary_source=T.loc[p, "tau_source"] if src == "kuntze" else
                           {"gaur": "Gaur 2022 Table 1", "knie": "Knie 2014 Tables 1/4"}[src],
                           primary_value=val, primary_quantity="tau = 1/k" if src == "kuntze" else "t1/2",
                           primary_s=T.loc[p, q], ratio_curated_over_primary=t_b / T.loc[p, q], d_lambda_nm=lam_b - lam)
            rows.append(rec)
    return rows


def averdunk_replicates():
    A = pd.read_csv(PRIMARY / "averdunk2026_SI_tableS3.csv").set_index("compound")
    reps = {c: A.loc[c, ["t_half_h_rep1", "t_half_h_rep2", "t_half_h_rep3"]].to_numpy(float) for c in A.index}
    rows = []
    for c, r in reps.items():
        rows.append(dict(compound=c, mean_h=r.mean(), sd_ddof0=r.std(ddof=0), sd_ddof1=r.std(ddof=1),
                         sigma_printed=A.loc[c, "sigma_h"], table1_value=A.loc[c, "table1_value_h"],
                         table1_pm=A.loc[c, "table1_pm_h"],
                         table1_consistent=bool(abs(A.loc[c, "mean_h"] - A.loc[c, "table1_value_h"]) <= 0.0501
                                                and abs(A.loc[c, "sigma_h"] - A.loc[c, "table1_pm_h"]) <= 0.0501)))
    members, coeffs = ["4a", "4f", "4p"], [1, -2, 1]
    lnt = {c: np.log(reps[c]) for c in members}
    I = -sum(k * lnt[c].mean() for k, c in zip(coeffs, members))
    var = [(k * lnt[c].std(ddof=1) / sqrt(3)) ** 2 for k, c in zip(coeffs, members)]
    se = sqrt(sum(var))
    df = sum(var) ** 2 / sum(v ** 2 / 2 for v in var)
    kit = sqrt(sum((k * A.loc[c, "table1_pm_h"] / A.loc[c, "table1_value_h"]) ** 2 for k, c in zip(coeffs, members)))
    summary = dict(I_ln_k_from_replicates=I, se_mean_based=se, welch_df=df,
                   ci95_halfwidth=stats.t.ppf(0.975, df) * se, t_stat=I / se,
                   p_two_sided=2 * stats.t.sf(abs(I / se), df), session1_sd=kit)
    return rows, summary


VERDICTS = [
    dict(cycle="C01", verdict="T1 confirmed", source="Averdunk 2026 Table 1 + SI Table S3",
         temperature="20 °C (caption, explicit); 4n/4o/4q 40 °C (footnote a)", solvent="MeCN",
         reason="values identical to kit; ± = population SD (ddof 0) of 3 replicates; I_ln k 0.575, SE 0.060, df 2.3"),
    dict(cycle="C02", verdict="T1 confirmed", source="Ahmed 2017 Table 1 (cpd 2, 6, 1, 4); Kuntze 2022 reprints it",
         temperature="25 °C explicit (caption); base 2 and corner 1 Arrhenius from 50/60/70 °C (footnote a)",
         solvent="MeCN",
         reason="all 4 corners match the curated rows; I_ln k 2.47 ± 0.12 (printed ± as 1 sd; ESI: Arrhenius half-range "
                "or single-fit SE), I_abs +0.023 eV; corner 6 (258 s) was notably shorter on repetition months later (ESI); "
                "Kuntze Table 2 swaps the tau of its 2-F and 3-F rows and prints 4-F optics for 3-F"),
    dict(cycle="C03", verdict="excluded", source="Ahmed 2017 Table 1 / Kuntze 2022 Table 2",
         temperature="25 °C", solvent="MeCN",
         reason="curated B052 (2-pyrrolidinyl/2'-piperidinyl) exists in neither source; its 488 nm / 1.2 s are Ahmed 7 "
                "(2,2'-dipyrrolidinyl), so the cycle is ill-defined"),
    dict(cycle="C04", verdict="T1 confirmed", source="Ahmed 2017 Table 1 (cpd 3, 9, 1, 4); Kuntze 2022 reprints it",
         temperature="25 °C explicit (caption); base 3, A 9 and B 1 Arrhenius from 50/60/70 °C (footnote a)",
         solvent="MeCN",
         reason="all 4 corners match the curated rows; AB is 15.2 ± 0.1 s in the original, no unit error; I_ln k 7.41 "
                "± 0.37 (printed ±; 0.35 with ESI values), dominated by base 430 ± 143 h, extrapolated from 60-70 °C per "
                "Fig. S26; I_abs +0.015 eV, below the integer-nm floor"),
    dict(cycle="C05", verdict="T1 confirmed (60 °C)", source="Knie 2014 Table 4 (t1/2 exptl) + Table 1 (lambda)",
         temperature="60 °C explicit (Table 4, Fig. 5); lambda at 25 °C", solvent="MeCN",
         reason="all 4 corners match; Griffiths k = ln2/(t1/2 h x 3600) exactly; I_ln k -0.308, rounding sd 0.058; "
                "no replicate ± printed"),
    dict(cycle="C06", verdict="T1 confirmed (60 °C)", source="Knie 2014 Table 4 (t1/2 exptl) + Table 1 (lambda)",
         temperature="60 °C explicit", solvent="MeCN",
         reason="all 3 structures match; I_ln k -0.427, rounding sd 0.027; no replicate ± printed"),
    dict(cycle="C07", verdict="T1 confirmed", source="Gaur 2022 Table 1 (Byadi ref 23)",
         temperature="25 °C (3a, 3b measured; 3c, 3d Arrhenius-estimated)", solvent="DMSO",
         reason="all 4 corners match curated rows (<=0.4%); I_ln k -0.722 from printed t1/2; the printed k of 3a is 10x "
                "off its own t1/2 (k column would give -2.99)"),
]


def write(path, rows):
    fields = []
    for r in rows:
        fields += [k for k in r if k not in fields]
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main():
    K_printed, A, G, N = load_kuntze(), load_ahmed(), load_gaur(), load_knie()
    K = kuntze_corrected(K_printed, A)
    corners = corner_audit(K, G, N)
    write(RESULTS / "primary_corner_audit.csv", corners)
    write(RESULTS / "kuntze_vs_ahmed.csv", kuntze_vs_ahmed(K_printed, A))
    write(RESULTS / "ahmed_esi_check.csv", ahmed_esi_check(A))
    cyc = []
    for name, mem, co in kuntze_designs():
        src = sorted(set(K.loc[m, "tau_source"].split(" cpd")[0] for m in mem))
        cyc.append(dict(source=" + ".join(src) + " (MeCN, 25 °C, tau)", scaffold="4,4'-diOMe azobenzene", design=name,
                        members=";".join(mem), **cycle(K, mem, co, "lambda1_nm"),
                        I_abs_last_band_eV=cycle(K, mem, co, "lambda_last_nm")["I_abs_eV"],
                        I_ln_k_kuntze_as_printed=cycle(K_printed, mem, co, "lambda1_nm")["I_ln_k"]))
    for name, mem, co in KNIE_DESIGNS:
        cyc.append(dict(source="Knie 2014 Tables 1/4 (MeCN, 60 °C, t1/2)", scaffold="ortho-F azobenzene, para-CO2Et",
                        design=name, members=";".join(mem), **cycle(N, mem, co, "lambda1_nm"),
                        I_abs_last_band_eV=cycle(N, mem, co, "lambda_last_nm")["I_abs_eV"]))
    for name, mem, co in GAUR_DESIGNS:
        G2 = G.assign(lambda1_nm=G.lambda1_nm_E.astype(float))
        rec = dict(source="Gaur 2022 Table 1 (DMSO, 25 °C, t1/2)", scaffold=G.loc[mem[0], "heterocycle"], design=name,
                   members=";".join(mem), **cycle(G2, mem, co, "lambda1_nm"))
        rec["I_ln_k_from_k_column"] = sum(c * G.loc[m, "ln_k_from_k_column"] for c, m in zip(co, mem))
        cyc.append(rec)
    write(RESULTS / "primary_cycles.csv", cyc)
    reps, summ = averdunk_replicates()
    write(RESULTS / "averdunk_replicates.csv", reps + [dict(compound="C01 SUMMARY", **summ)])
    write(RESULTS / "source_verdicts_session2b.csv", VERDICTS)
    return K, G, N, corners, cyc, reps, summ


if __name__ == "__main__":
    K, G, N, corners, cyc, reps, summ = main()
    pd.set_option("display.width", 250)
    print(pd.DataFrame(corners)[["cycle", "corner", "curated_row", "primary_compound", "structure_match", "curated_lambda_nm",
                                 "primary_lambda_nm", "curated_t12_s", "primary_value", "ratio_curated_over_primary"]].to_string())
    print(pd.DataFrame(cyc)[["design", "I_abs_eV", "upper90_I_abs_at_rounding", "I_ln_k", "sd_I_ln_k_rounding",
                             "n_corners_with_pm", "sd_I_ln_k_reported_pm", "I_ln_k_kuntze_as_printed"]].round(4).to_string())
    print({k: round(v, 4) for k, v in summ.items()})
    print([r["compound"] for r in reps if not r.get("table1_consistent", True)])
