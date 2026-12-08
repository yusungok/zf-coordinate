"""Session 2: primary-source audit of the T2 candidates C02-C07 and the Averdunk C01 cycle.

Every number here is recomputed from the stored original values (value_orig + unit_orig in
data/normalized/measurements.csv, or data/averdunk_table1.csv), never from the normalized column,
so the audit checks the normalization as well as the interaction. Primary articles could not be
read from this environment; what is and is not verified is written into each row.

Outputs: results/c04_corner_audit.csv, results/source_audit_session2.csv,
results/averdunk_crosscheck.csv, results/blocked_sources.csv
"""
import csv
from math import log, sqrt

import pandas as pd

from match_cycles import RESULTS
from normalize_sources import HC, OUT, ROOT

LN2 = log(2.0)
TO_S = {"s": 1.0, "min": 60.0, "h": 3600.0}
# the seven rows excluded in session 1 for an exact x60 / x3600 disagreement between the two tables
UNIT_CONFLICT_ROWS = {"B162", "B168", "B274", "B275", "B347", "B410", "B783"}
TOL_ABS_EV = 0.02
Z90 = 1.6448536269514722

# cycle definitions: (row ids in corner order base, A, B, AB) and coefficients
CYCLES = {
    "C02": (("B119", "B050", "B539", "B532"), (1, -1, -1, 1)),
    "C03": (("B050", "B052", "B539", "B540"), (1, -1, -1, 1)),
    "C04": (("B250", "B046", "B539", "B532"), (1, -1, -1, 1)),
    "C05": (("G031", "G040", "G036", "G039"), (1, -1, -1, 1)),
    "C06": (("G032", "G038", "G037"), (1, -2, 1)),
    "C07": (("B044", "B054", "B061", "B064"), (1, -1, -1, 1)),
}
CORNER_NAMES = ("base", "A", "B", "AB")
KUNTZE = "10.1007/s43630-021-00145-4 (Kuntze et al. 2022, candidate, NOT verified as Byadi Ref 5/22/23)"
BLEGER = "10.1021/ja310323y (Bleger et al. 2012, candidate, NOT verified)"
JOC = "10.1021/acs.joc.2c00088 (J. Org. Chem. 2022, candidate, NOT verified)"
CANDIDATE_PRIMARY = {"C02": KUNTZE, "C03": KUNTZE, "C04": KUNTZE, "C05": BLEGER, "C06": BLEGER, "C07": JOC}


def half_life_s(value, unit):
    unit = unit.split(" ")[0]
    return float(value) * TO_S[unit]


def load_rows():
    M = pd.read_csv(OUT / "measurements.csv", keep_default_na=False)
    M["row"] = M.meas_id.str.split(":").str[0]
    out = {}
    for row, g in M.groupby("row"):
        rec = dict(row=row, mol_id=g.mol_id.iloc[0], smiles=g.smiles_raw.iloc[0], dataset=g.dataset.iloc[0],
                   source_row=g.source_row.iloc[0], primary_ref=g.primary_ref.iloc[0])
        if row.startswith("B"):
            lam, t = g[g.meas_id.str.endswith(":lambda")], g[g.meas_id.str.endswith(":t12")]
            if len(lam):
                rec.update(lambda_nm=float(lam.value_orig.iloc[0]), band="unassigned (Byadi 'lambda')")
            if len(t):
                ts = half_life_s(t.value_orig.iloc[0], t.unit_orig.iloc[0])
                rec.update(t12_orig=f"{t.value_orig.iloc[0]} {t.unit_orig.iloc[0]}", t12_s=ts, k_s=LN2 / ts,
                           solvent=t.solvent_orig.iloc[0], temperature="미기재 (Byadi table has no temperature column)")
        else:
            for band in ("pipi", "npi"):
                e = g[g.meas_id.str.endswith(f":E_{band}")]
                if len(e):
                    rec[f"lambda_{band}_nm"] = float(e.value_orig.iloc[0])
            rec["lambda_nm"], rec["band"] = rec.get("lambda_pipi_nm"), "E pi-pi*"
            k = g[g.meas_id.str.endswith(":k")]
            if len(k):
                kv = float(k.value_orig.iloc[0])
                rec.update(t12_orig=f"k = {k.value_orig.iloc[0]} {k.unit_orig.iloc[0]}", k_s=kv, t12_s=LN2 / kv,
                           solvent=k.solvent_orig.iloc[0], temperature="60 °C (dataset solvent field 'MeCN at 60C')")
        out[row] = rec
    return out


def interaction(values, coeffs):
    return sum(c * v for c, v in zip(coeffs, values))


def sd_abs_per_nm(lams, coeffs):
    """sd of I_abs per 1 nm of independent wavelength error on every corner."""
    return sqrt(sum((c * HC / l ** 2) ** 2 for c, l in zip(coeffs, lams)))


def rounding_floor(lams, coeffs):
    """Integer-nm reporting alone: uniform +-0.5 nm per corner -> sd 1/sqrt(12) nm."""
    return sd_abs_per_nm(lams, coeffs) / sqrt(12.0)


def is_hour_grid(t_s, sig=3):
    """True if t_s / 3600 is a number with at most `sig` significant figures (e.g. 430, 41.8, 0.00422 h),
    i.e. the stored seconds look like an hours value converted by x3600."""
    h = t_s / 3600.0
    return abs(h - float(f"{h:.{sig}g}")) <= 1e-9 * max(h, 1e-12)


def corner_audit(rows):
    ids, coeffs = CYCLES["C04"]
    recs = []
    for name, rid in zip(CORNER_NAMES, ids):
        r = rows[rid]
        recs.append(dict(
            corner=name, byadi_row=rid, byadi_sheet_row=r["source_row"], mol_id=r["mol_id"], smiles=r["smiles"],
            primary_doi=f"미확인; {KUNTZE}", table_page="미확인 (article not reachable)",
            lambda_orig=f"{r['lambda_nm']:g} nm ({r['band']})", t12_orig=r["t12_orig"],
            t12_h_equivalent=round(r["t12_s"] / 3600, 6), on_hour_grid=is_hour_grid(r["t12_s"]),
            temperature=f"{r['temperature']} (RT/25 °C 구분 불가)", solvent=r["solvent"],
            k_s=r["k_s"], ln_k=log(r["k_s"]), E_abs_eV=HC / r["lambda_nm"],
            in_unit_conflict_7=rid in UNIT_CONFLICT_ROWS))
    lams = [rows[i]["lambda_nm"] for i in ids]
    I_abs = interaction([HC / l for l in lams], coeffs)
    I_lnk = interaction([log(rows[i]["k_s"]) for i in ids], coeffs)
    per_nm = sd_abs_per_nm(lams, coeffs)
    floor = rounding_floor(lams, coeffs)
    summary = dict(I_abs_eV=I_abs, I_ln_k=I_lnk, ratio_k_obs_over_additive=pow(2.718281828459045, I_lnk),
                   sd_I_abs_per_nm=per_nm, sd_I_abs_rounding_floor=floor,
                   upper90_at_rounding_floor=I_abs + Z90 * floor,
                   max_sd_lambda_nm_for_equivalence=(TOL_ABS_EV - I_abs) / Z90 / per_nm,
                   per_corner_sd_ln_needed_for_2sigma=I_lnk / 2 / sqrt(sum(c * c for c in coeffs)),
                   I_ln_k_if_AB_x3600=I_lnk - log(3600), I_ln_k_if_AB_x60=I_lnk - log(60))
    return recs, summary


def cycle_audit(rows):
    out = []
    for cid, (ids, coeffs) in CYCLES.items():
        r = [rows[i] for i in ids]
        lams = [x["lambda_nm"] for x in r]
        rec = dict(cycle_id=cid, rows=";".join(ids), mol_ids=";".join(x["mol_id"] for x in r),
                   solvent=";".join(sorted({x["solvent"] for x in r})),
                   temperature=";".join(sorted({x["temperature"] for x in r})),
                   I_abs_eV=interaction([HC / l for l in lams], coeffs),
                   I_ln_k=interaction([log(x["k_s"]) for x in r], coeffs),
                   sd_I_abs_per_nm=sd_abs_per_nm(lams, coeffs), sd_I_abs_rounding_floor=rounding_floor(lams, coeffs),
                   lambda_nm=";".join(f"{l:g}" for l in lams), t12_s=";".join(f"{x['t12_s']:.6g}" for x in r),
                   hour_grid=";".join("y" if is_hour_grid(x["t12_s"]) else "n" for x in r),
                   in_unit_conflict_7=any(i in UNIT_CONFLICT_ROWS for i in ids),
                   candidate_primary=CANDIDATE_PRIMARY[cid])
        if all("lambda_npi_nm" in x for x in r):
            rec["I_abs_npi_eV"] = interaction([HC / x["lambda_npi_nm"] for x in r], coeffs)
        out.append(rec)
    byadi_twin = {"C05": ("B750", "B193", "B251", "B192"), "C06": ("B196", "B195", "B292")}
    for rec in out:
        if rec["cycle_id"] in byadi_twin:
            twin = [rows[i] for i in byadi_twin[rec["cycle_id"]]]
            mine = [rows[i] for i in rec["rows"].split(";")]
            rec["max_abs_dlnk_vs_byadi_twin"] = max(abs(log(a["k_s"]) - log(b["k_s"])) for a, b in zip(mine, twin))
    return out


VERDICTS = {
    "C02": ("T2 unresolved", "Byadi subset 4 (Refs 5/22/23 군) 행; 원문 표를 읽지 못해 온도(RT vs 25 °C)와 λ band가 미확인이다."),
    "C03": ("T2 unresolved", "A 모서리 B052(488 nm)만 다른 세 모서리(341~357 nm)와 140 nm 떨어져 band 혼합 가능성이 I_abs = 1.23 eV를 지배하는데 band 표기가 없다."),
    "C04": ("T2 unresolved", "네 모서리 모두 단위 충돌 7건과 무관하고 시간 값은 시간 단위 격자 위에 있으나, 원문 표·온도·band가 미확인이다."),
    "C05": ("T2 unresolved", "열적 값은 Griffiths 'MeCN at 60C'(명시적 60 °C)이고 Byadi subset 5는 같은 k의 재수록(|Δln k| < 3e-4)이라 독립 source가 아니며, 원문 표가 미확인이다."),
    "C06": ("T2 unresolved", "C05와 같은 60 °C 단일 source; 대칭 3구조 사이클이며 원문 표가 미확인이다."),
    "C07": ("T2 unresolved", "DMSO의 arylazopyrrole 유일 사이클; 원문 표·온도·band가 미확인이다."),
}


def averdunk_crosscheck():
    A = pd.read_csv(ROOT / "data/averdunk_table1.csv", keep_default_na=False).set_index("id")
    ids, coeffs = ("4a", "4f", "4p"), (1, -2, 1)
    t = [float(A.loc[i, "half_life_h"]) for i in ids]
    s = [float(A.loc[i, "reported_pm_h"]) for i in ids]
    I_lnk = -interaction([log(x) for x in t], coeffs)  # ln k = ln ln2 - ln t; ln ln2 cancels (sum coeff = 0)
    var_terms = [(c * si / ti) ** 2 for c, si, ti in zip(coeffs, s, t)]
    sd = sqrt(sum(var_terms))
    lams = [float(A.loc[i, "lambda_nm"]) for i in ids]
    rows = [dict(quantity="I_ln_k (3,5-diMe, base 4a, A 4f x2, AB 4p)", value=I_lnk,
                 formula="ln(t_4f^2 / (t_4a * t_4p))", note="thermal_C = 20 for all three in kit copy")]
    rows.append(dict(quantity="sd if ± = 1 sd of t1/2", value=sd,
                     formula="sqrt((s_4p/t_4p)^2 + 4 (s_4f/t_4f)^2 + (s_4a/t_4a)^2)",
                     note="independent errors, first-order decay, linearised dln t = dt/t"))
    for i, v in zip(ids, var_terms):
        rows.append(dict(quantity=f"variance share {i}", value=v / sum(var_terms), formula="", note=""))
    rows.append(dict(quantity="sd if ± = 95% half-width", value=sd / 1.96, formula="sd(1 sd case)/1.96", note=""))
    rows.append(dict(quantity="z (± = 1 sd)", value=I_lnk / sd, formula="", note=""))
    rows.append(dict(quantity="I_abs_eV", value=interaction([HC / l for l in lams], coeffs), formula="E(4p) - 2E(4f) + E(4a)",
                     note="347, 347, 350 nm"))
    om = [float(A.loc[i, "half_life_h"]) for i in A.index if A.loc[i, "position"] in ("o", "m")]
    p = [float(A.loc[i, "half_life_h"]) for i in A.index if A.loc[i, "position"] == "p"]
    rows.append(dict(quantity="mean t1/2 ortho+meta mono (h)", value=sum(om) / len(om), formula="4b-4i",
                     note="search-snippet level: article text says ~100 h"))
    rows.append(dict(quantity="mean t1/2 para mono (h)", value=sum(p) / len(p), formula="4j-4m",
                     note="search-snippet level: article text says ~50 h"))
    rows.append(dict(quantity="rows at 40 °C in kit copy", value=float((A.thermal_C.astype(str) == "40").sum()),
                     formula=";".join(A.index[A.thermal_C.astype(str) == "40"]),
                     note="matches user-cited Table 1 footnote (4n, 4o, 4q)"))
    return rows


BLOCKED = [
    dict(doi="10.1186/s13321-025-00993-7", item="Byadi et al. 2025: 'Data collection and curation' + reference list entries 5, 22, 23",
         blocks="C02, C03, C04, C07 primary identification", hosts_tried="doi.org, link.springer.com, jcheminf.biomedcentral.com, pmc (PMC11963326), europepmc, chemrxiv (2024-4csd3), api.semanticscholar.org"),
    dict(doi="10.1007/s43630-021-00145-4", item="Kuntze et al. 2022 PPS 21:159: half-life/absorption table, experimental temperature statement, SI",
         blocks="C02-C04 T1 (if confirmed as Ref 5/22/23)", hosts_tried="link.springer.com, jyx.jyu.fi, researchportal.tuni.fi"),
    dict(doi="10.1021/acs.joc.2c00088", item="J. Org. Chem. 2022 azoheteroarene (ortho cyclic amine) table, DMSO t1/2 and temperature",
         blocks="C07 T1 (candidate source only)", hosts_tried="pubs.acs.org"),
    dict(doi="10.1021/ja310323y", item="Bleger et al. 2012 JACS 134:20597, SI kinetics table (60 °C MeCN rates?) and lambda bands",
         blocks="C05, C06 T1 (candidate source only)", hosts_tried="pubs.acs.org, dare.uva.nl"),
    dict(doi="10.1002/anie.8543657", item="Averdunk & Wegner 2026 Angew. Chem. Table 1 + footnotes (definition of ±, n replicates, 20 °C vs RT), SI kinetics",
         blocks="C01 independent value check and ± definition", hosts_tried="onlinelibrary.wiley.com, pmc (PMC13749359), pubmed"),
]


def write(path, rows):
    fields = []
    for r in rows:
        fields += [k for k in r if k not in fields]
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


# pyrrolidinyl / piperidinyl pairs that differ only in the ortho cyclic amine (same dataset, subset, solvent)
PYRR_PIP_PAIRS = [("B054", "B064", "N-Me arylazopyrrole, DMSO"), ("B044", "B061", "6-F N-Me arylazopyrrole, DMSO"),
                  ("B053", "B060", "dimethylisoxazole, DMSO"), ("B051", "B062", "trimethylpyrazole, DMSO"),
                  ("B045", "B063", "bis-amide, water (amine changed on both rings)"), ("B532", "B540", "4,4'-diOMe azobenzene, MeCN (B532 = AB of C02 and C04; B540 = AB of C03)")]


def unit_detectability(rows):
    """Can the 7-conflict screen see a unit error at the C04 corners at all? A conflict is only detectable
    when the same molecule is in both tables; list every dataset each corner molecule occurs in."""
    M = pd.read_csv(OUT / "measurements.csv", keep_default_na=False)
    ids, coeffs = CYCLES["C04"]
    out = []
    for name, rid, c in zip(CORNER_NAMES, ids, coeffs):
        mol = rows[rid]["mol_id"]
        ds = sorted(set(M[(M.mol_id == mol) & (M.property == "ln_k")].dataset))
        out.append(dict(check="cross_dataset_coverage", corner=name, row=rid, mol_id=mol, datasets_with_t12=";".join(ds),
                        conflict_screen_possible=len(ds) > 1,
                        I_ln_k_if_this_corner_x60=self_shift(rows, c, log(60)),
                        I_ln_k_if_this_corner_x3600=self_shift(rows, c, log(3600))))
    for pyr, pip, label in PYRR_PIP_PAIRS:
        ratio = rows[pip]["t12_s"] / rows[pyr]["t12_s"]
        out.append(dict(check="pyrrolidinyl_vs_piperidinyl", row=f"{pyr}/{pip}", corner=label,
                        t12_pip_over_pyr=ratio, log10_ratio=log(ratio, 10)))
    return out


def self_shift(rows, coeff, dlnt):
    """I_ln k if this corner's stored t1/2 is too small by exp(dlnt) (true t larger): ln k drops by dlnt."""
    ids, coeffs = CYCLES["C04"]
    base = interaction([log(rows[i]["k_s"]) for i in ids], coeffs)
    return base - coeff * dlnt


def main():
    rows = load_rows()
    corners, c04 = corner_audit(rows)
    write(RESULTS / "c04_corner_audit.csv", corners + [dict(corner="SUMMARY", **c04)])
    cyc = cycle_audit(rows)
    for rec in cyc:
        rec["verdict"], rec["reason"] = VERDICTS[rec["cycle_id"]]
    write(RESULTS / "source_audit_session2.csv", cyc)
    av = averdunk_crosscheck()
    write(RESULTS / "averdunk_crosscheck.csv", av)
    write(RESULTS / "blocked_sources.csv", BLOCKED)
    write(RESULTS / "c04_unit_plausibility.csv", unit_detectability(rows))
    return corners, c04, cyc, av


if __name__ == "__main__":
    corners, c04, cyc, av = main()
    for c in corners:
        print({k: c[k] for k in ("corner", "byadi_row", "lambda_orig", "t12_orig", "t12_h_equivalent", "on_hour_grid", "k_s", "in_unit_conflict_7")})
    print({k: round(v, 5) for k, v in c04.items()})
    for r in cyc:
        print(r["cycle_id"], r["verdict"], round(r["I_abs_eV"], 4), round(r.get("I_abs_npi_eV", float("nan")), 4),
              round(r["I_ln_k"], 3), r["hour_grid"], r["temperature"], r.get("max_abs_dlnk_vs_byadi_twin", ""))
    for a in av:
        print(a["quantity"], round(a["value"], 5), a["formula"])
