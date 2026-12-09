"""Session 2b: recompute the candidate cycles from the primary tables the user supplied
(data/primary/*.csv, transcribed from the articles) and compare them with the curated rows.

Outputs
  results/primary_corner_audit.csv   every corner of C02-C04, C07 and C01: primary value vs curated value
  results/primary_cycles.csv         all two-site cycles that close inside one primary table (T1)
  results/averdunk_replicates.csv    C01 from the three replicates, with the ± definition reproduced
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
    return dict(I_abs_eV=I_abs, sd_I_abs_per_nm=sd_nm, upper90_I_abs_at_rounding=abs(I_abs) + Z90 * sd_nm / sqrt(12),
                I_ln_k=I_lnk, sd_I_ln_k_rounding=sd_round)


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


GAUR_DESIGNS = [("C07 pyrrole: F->H x pyr->pip", ["3c", "3a", "3d", "3b"], [1, -1, -1, 1]),
                ("isoxazole: H->F x pip->mor", ["1b", "1c", "1e", "1f"], [1, -1, -1, 1])]

# session-1 candidates mapped onto primary compounds; curated rows from the 2025 table
CANDIDATE_MAP = {
    "C02": ("kuntze", ["3-F", "3-pyr1", "1-F", "1-pyr"], ["B119", "B050", "B539", "B532"]),
    "C03": ("kuntze", ["3-pyr1", None, "1-F", "1-pip"], ["B050", "B052", "B539", "B540"]),
    "C04": ("kuntze", ["2-F", "2-pyr1", "1-F", "1-pyr"], ["B250", "B046", "B539", "B532"]),
    "C07": ("gaur", ["3c", "3a", "3d", "3b"], ["B044", "B054", "B061", "B064"]),
}


def curated():
    M = pd.read_csv(OUT / "measurements.csv", keep_default_na=False)
    M["row"] = M.meas_id.str.split(":").str[0]
    return M


def corner_audit(K, G):
    M = curated()
    rows = []
    for cid, (src, prim, cur) in CANDIDATE_MAP.items():
        T = K if src == "kuntze" else G
        for name, p, b in zip(("base", "A", "B", "AB"), prim, cur):
            mb = M[M.row == b]
            ik_b = mb.inchikey.iloc[0]
            t_b = float(mb[mb.meas_id.str.endswith(":t12")].value_orig.iloc[0])
            lam_b = float(mb[mb.meas_id.str.endswith(":lambda")].value_orig.iloc[0])
            rec = dict(cycle=cid, corner=name, curated_row=b, curated_smiles=mb.smiles_raw.iloc[0],
                       curated_lambda_nm=lam_b, curated_t12_s=t_b)
            if p is None:
                same = [c for c in T.index if T.loc[c, "inchikey"] == ik_b]
                rec.update(primary_compound="none with this structure",
                           note="curated SMILES (2-pyrrolidinyl/2'-piperidinyl) has no counterpart in Table 2; its values "
                                "(488 nm, 1.2 s) are those of 3-pyr2 (2,2'-dipyrrolidinyl)" if not same else "")
            else:
                ok = T.loc[p, "inchikey"] == ik_b
                q = T.loc[p, "tau_s"] if src == "kuntze" else T.loc[p, "t_half_s"]
                lam = T.loc[p, "lambda1_nm"] if src == "kuntze" else float(T.loc[p, "lambda1_nm_E"])
                rec.update(primary_compound=p, structure_match=ok, primary_lambda_nm=lam,
                           primary_value=T.loc[p, "tau_reported"] if src == "kuntze" else T.loc[p, "t_half_reported"],
                           primary_quantity="tau = 1/k" if src == "kuntze" else "t1/2",
                           primary_s=q, ratio_curated_over_primary=t_b / q, d_lambda_nm=lam_b - lam)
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
    dict(cycle="C02", verdict="T2 unresolved", source="Kuntze 2022 Table 2 (f: Ahmed 2017 data)",
         temperature="25 °C (footnote c)", solvent="MeCN",
         reason="base 3-F: primary row prints lambda/epsilon identical to 4-F, and tau (430 h) is the value the curated "
                "table gives to 2,6-diF; I_ln k 0.52 (primary) vs 2.46 (curated), Ahmed 2017 decides"),
    dict(cycle="C03", verdict="excluded", source="Kuntze 2022 Table 2",
         temperature="25 °C", solvent="MeCN",
         reason="curated B052 (2-pyrrolidinyl/2'-piperidinyl) does not exist in the source; its 488 nm / 1.2 s belong "
                "to 3-pyr2 (2,2'-dipyrrolidinyl), so the cycle is ill-defined"),
    dict(cycle="C04", verdict="T1 confirmed", source="Kuntze 2022 Table 2 (f: Ahmed 2017 data)",
         temperature="25 °C (footnote c; slow corners Arrhenius-extrapolated from 50-70 °C)", solvent="MeCN",
         reason="3 of 4 corners match curated rows (<=1.3%); no unit error at AB (15 s; 0.0042 h in Table S6); base "
                "2-F 60 h vs curated 430 h gives I_ln k 9.40 (primary) vs 7.41 (curated): sign and size hold either way"),
    dict(cycle="C05", verdict="T2 unresolved", source="not supplied (Bleger 2012 has no MeCN 60 °C kinetics)",
         temperature="60 °C (2022 table field only)", solvent="MeCN",
         reason="thermal source not in Bleger 2012; likely Knie et al. Chem. Eur. J. 2014 (not read)"),
    dict(cycle="C06", verdict="T2 unresolved", source="not supplied; optical of corners 1 and 3 match Bleger 2012 Table S1",
         temperature="60 °C (2022 table field only)", solvent="MeCN",
         reason="same as C05"),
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
    K, G = load_kuntze(), load_gaur()
    corners = corner_audit(K, G)
    write(RESULTS / "primary_corner_audit.csv", corners)
    cyc = []
    for name, mem, co in kuntze_designs():
        cyc.append(dict(source="Kuntze 2022 Table 2 (MeCN, 25 °C, tau)", scaffold="4,4'-diOMe azobenzene", design=name,
                        members=";".join(mem), **cycle(K, mem, co, "lambda1_nm"),
                        I_abs_last_band_eV=cycle(K, mem, co, "lambda_last_nm")["I_abs_eV"]))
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
    return K, G, corners, cyc, reps, summ


if __name__ == "__main__":
    K, G, corners, cyc, reps, summ = main()
    pd.set_option("display.width", 250)
    print(pd.DataFrame(corners)[["cycle", "corner", "curated_row", "primary_compound", "structure_match", "curated_lambda_nm",
                                 "primary_lambda_nm", "curated_t12_s", "primary_value", "ratio_curated_over_primary"]].to_string())
    print(pd.DataFrame(cyc)[["design", "members", "I_abs_eV", "upper90_I_abs_at_rounding", "I_ln_k", "sd_I_ln_k_rounding"]].round(4).to_string())
    print({k: round(v, 4) for k, v in summ.items()})
    print([r["compound"] for r in reps if not r.get("table1_consistent", True)])
