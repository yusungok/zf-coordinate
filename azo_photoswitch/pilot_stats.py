"""Uncertainty, dependence, temperature artifacts, equivalence sensitivity and the additive
fourth-corner baseline for the single verified scaffold (Averdunk Table 1), plus the both-axis
cycle candidates from the aggregated tables.

Assumptions are parameters and are written next to every output that uses them:
  * the table '±' is treated as 1 sigma of t1/2 (sensitivity: as a 95 % half-width, sigma = ±/1.96)
  * optical peaks carry no reported uncertainty; sigma_lambda in {0.5, 1, 2} nm is a sensitivity grid
  * Arrhenius Ea for the 20->40 °C bias analysis is an assumed range, not a measured value
"""
import csv
from math import log, sqrt
from pathlib import Path

import numpy as np

from run_pilot import HC, ROOT, analyze, load

RESULTS = ROOT / "results"
R_GAS = 8.314462618  # J mol^-1 K^-1
Z90 = 1.6448536
TOL_ABS = (0.01, 0.02, 0.05)          # eV; 0.02 eV ~ 2 nm at 350 nm is the pre-set primary tolerance
TOL_LNK = (0.10, log(1.25), log(1.5))  # ln-units; ln 1.25 (25 % in k) is the pre-set primary tolerance
SIG_LAMBDA = (0.5, 1.0, 2.0)          # nm, assumed


def design_vectors(index, design):
    ids = [design[k] for k in ("base", "A", "B", "AB")]
    coef = {}
    for i, c in zip(ids, (1, -1, -1, 1)):
        coef[i] = coef.get(i, 0) + c  # symmetric cycle: A == B gets coefficient -2
    return coef


def sigma_ln_k(index, coef, scale=1.0):
    """sd of sum c_i ln k_i with sd(ln k_i) = sd(t_i)/t_i (first order, independent errors)."""
    return sqrt(sum((c * index[i]["reported_pm_h"] / scale / index[i]["half_life_h"]) ** 2 for i, c in coef.items()))


def sigma_abs(index, coef, sig_nm):
    return sqrt(sum((c * HC / index[i]["lambda_nm"] ** 2 * sig_nm) ** 2 for i, c in coef.items()))


def verdict(value, sigma, tol):
    lo, hi = value - Z90 * sigma, value + Z90 * sigma
    equiv = -tol < lo and hi < tol
    nonzero = lo > 0 or hi < 0
    return {(True, False): "equivalent", (False, True): "nonzero", (True, True): "nonzero_but_within_tol",
            (False, False): "inconclusive"}[(equiv, nonzero)]


def uncertainty_table(index, designs):
    out = []
    for d in designs:
        coef = design_vectors(index, d)
        rec = dict(design=d["design"], base=d["base"], A=d["A"], B=d["B"], AB=d["AB"],
                   I_abs_eV=d["optical_interaction_eV"], I_lnk=d["interaction_ln_k"], thermal_status=d["thermal_status"])
        for s in SIG_LAMBDA:
            sa = sigma_abs(index, coef, s)
            rec[f"sd_I_abs_eV@{s}nm"] = round(sa, 5)
            rec[f"abs_verdict@{s}nm,tol0.02"] = verdict(d["optical_interaction_eV"], sa, 0.02)
        if d["thermal_status"] == "matched":
            s1, s95 = sigma_ln_k(index, coef), sigma_ln_k(index, coef, 1.96)
            rec.update({"sd_I_lnk(±=1sd)": round(s1, 4), "z(±=1sd)": round(d["interaction_ln_k"] / s1, 2),
                        "sd_I_lnk(±=95%)": round(s95, 4)})
            for t in TOL_LNK:
                rec[f"lnk_verdict(±=1sd),tol{t:.3f}"] = verdict(d["interaction_ln_k"], s1, t)
        out.append(rec)
    return out


def square_dependence(index, designs):
    """Rank and error correlation of the 18 position x group squares."""
    sq = [d for d in designs if d["design"] == "position_x_group"]
    ids = sorted({d[k] for d in sq for k in ("base", "A", "B", "AB")})
    C = np.zeros((len(sq), len(ids)))
    for r, d in enumerate(sq):
        for i, c in design_vectors(index, d).items():
            C[r, ids.index(i)] = c
    sd = np.array([index[i]["reported_pm_h"] / index[i]["half_life_h"] for i in ids])
    cov = C @ np.diag(sd ** 2) @ C.T
    corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
    off = corr[~np.eye(len(sq), dtype=bool)]
    shared = (np.abs(C) @ np.abs(C).T)[~np.eye(len(sq), dtype=bool)]
    return dict(n_squares=len(sq), n_molecules=len(ids), rank=int(np.linalg.matrix_rank(C)),
                frac_pairs_sharing_molecule=float(np.mean(shared > 0)),
                max_abs_error_corr=float(np.max(np.abs(off))), mean_abs_error_corr=float(np.mean(np.abs(off))))


def temperature_artifact(index):
    """Naive interactions that ignore the 40 °C footnote, and the 20 °C value implied by Arrhenius
    corrections over an assumed Ea range."""
    c = (1 / 293.15 - 1 / 313.15) / R_GAS  # per J/mol
    t = {i: index[i]["half_life_h"] for i in index}
    out = []
    naive_26 = log(t["4b"] ** 2 / t["4a"] / t["4n"])
    for ea in (80e3, 90e3, 100e3):
        out.append(dict(case="symmetric_2_6_Me (4a,4b,4b,4n)", naive_I_lnk=round(naive_26, 4),
                        assumption=f"Ea(4n)={ea/1e3:.0f} kJ/mol", temperature_term=round(ea * c, 3),
                        I_lnk_at_20C=round(naive_26 - ea * c, 3),
                        implied_t_half_4n_20C_h=round(t["4n"] * np.exp(ea * c), 0)))
    naive_po = log(t["4j"] * t["4n"] / t["4a"] / t["4o"])
    for dea in (-10e3, -5e3, 0.0, 5e3, 10e3):
        out.append(dict(case="para_Me_x_ortho_pair (4a,4j,4n,4o)", naive_I_lnk=round(naive_po, 4),
                        assumption=f"Ea(4o)-Ea(4n)={dea/1e3:+.0f} kJ/mol", temperature_term=round(dea * c, 3),
                        I_lnk_at_20C=round(naive_po - dea * c, 3), implied_t_half_4n_20C_h=""))
    return out


def fourth_corner(index, designs):
    """Additive baseline for the unseen corner. Square-level: the additive error of the fourth corner
    equals |I|. Grid-level: two-way additive model (position + group) refit without the held-out
    molecule (leave-one-molecule-out over the 12 alkyl compounds)."""
    sq = [d for d in designs if d["design"] == "position_x_group"]
    grid = {(r["position"], r["group"]): r for r in index.values() if r["group"]}
    pos, grp = ("o", "m", "p"), ("Me", "Et", "iPr", "tBu")
    cells = [(p, g) for p in pos for g in grp]
    y = {"abs": {c: HC / grid[c]["lambda_nm"] for c in cells},
         "lnk": {c: log(log(2) / (grid[c]["half_life_h"] * 3600)) for c in cells}}
    out = dict(square_MAE_abs_eV=float(np.mean([abs(d["optical_interaction_eV"]) for d in sq])),
               square_MAE_lnk=float(np.mean([abs(d["interaction_ln_k"]) for d in sq])), n_squares=len(sq))
    for key in ("abs", "lnk"):
        errs, null = [], []
        for held in cells:
            train = [c for c in cells if c != held]
            X = np.array([[1.0] + [c[0] == p for p in pos[1:]] + [c[1] == g for g in grp[1:]] for c in train], float)
            beta, *_ = np.linalg.lstsq(X, np.array([y[key][c] for c in train]), rcond=None)
            xh = np.array([1.0] + [held[0] == p for p in pos[1:]] + [held[1] == g for g in grp[1:]], float)
            errs.append(xh @ beta - y[key][held])
            null.append(np.mean([y[key][c] for c in train if c[0] == held[0]]) - y[key][held])
        out[f"twoway_LOO_MAE_{key}"] = float(np.mean(np.abs(errs)))
        out[f"twoway_LOO_max_{key}"] = float(np.max(np.abs(errs)))
        out[f"position_mean_LOO_MAE_{key}"] = float(np.mean(np.abs(null)))
        out[f"twoway_LOO_errors_{key}"] = {f"{p}-{g}": round(float(e), 4) for (p, g), e in zip(cells, errs)}
    return out


def scatter(rows_unc, candidates, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    blue, orange, aqua, ink, ink2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.3))
    for ax in axes:
        ax.axhline(0, color="#d0d0d0", lw=1, zorder=0)
        ax.axvline(0, color="#d0d0d0", lw=1, zorder=0)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(colors=ink2)
    ax = axes[0]
    sq = [r for r in rows_unc if r["design"] == "position_x_group"]
    ax.errorbar([r["I_abs_eV"] for r in sq], [r["I_lnk"] for r in sq],
                xerr=[r["sd_I_abs_eV@1.0nm"] for r in sq], yerr=[r["sd_I_lnk(±=1sd)"] for r in sq],
                fmt="o", ms=7, color=blue, mec="white", mew=1.5, elinewidth=1.2, capsize=0,
                label="position × group squares (18; rank 6)")
    sym = [r for r in rows_unc if r["design"] == "symmetric_3_5_Me"]
    ax.errorbar([r["I_abs_eV"] for r in sym], [r["I_lnk"] for r in sym],
                xerr=[r["sd_I_abs_eV@1.0nm"] for r in sym], yerr=[r["sd_I_lnk(±=1sd)"] for r in sym],
                fmt="D", ms=8, color=orange, mec="white", mew=1.5, elinewidth=1.2, capsize=0,
                label="3,5-diMe symmetric cycle")
    ax.annotate("3,5-diMe", (sym[0]["I_abs_eV"], sym[0]["I_lnk"]), xytext=(8, 4), textcoords="offset points", color=ink, fontsize=9)
    ax.axvspan(-0.02, 0.02, color="#f2f2f2", zorder=-1)
    ax.axhspan(-log(1.25), log(1.25), color="#f2f2f2", zorder=-1)
    ax.set_title("T1: Averdunk Table 1 (MeCN, 20 °C)\nerror bars: ± as 1 sd; optical sd at assumed 1 nm", fontsize=10, color=ink, loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    ax = axes[1]
    ax.scatter([r["I_abs_eV"] for r in sq + sym], [r["I_lnk"] for r in sq + sym], s=36, color=blue, ec="white", lw=1.2,
               marker="o", label="T1 (Averdunk), shown for scale")
    for c in candidates:
        ax.scatter(c["I_abs"], c["I_lnk"], s=60, facecolor="white", ec=aqua, lw=2, marker="s", zorder=3)
        ax.annotate(c["label"], (c["I_abs"], c["I_lnk"]), xytext=c.get("offset") or (7, 3), textcoords="offset points",
                    fontsize=8.5, color=ink, arrowprops=dict(arrowstyle="-", color="#b0b0b0", lw=0.8) if c.get("offset") else None)
    ax.scatter([], [], s=60, facecolor="white", ec=aqua, lw=2, marker="s", label="T2 candidates: temperature & primary source unverified")
    ax.set_title("All both-axis cycles after de-duplication\n(no uncertainty available for T2)", fontsize=10, color=ink, loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1)
    ax.text(0.99, 0.97, "labels = cycle_id in results/distinct_cycles.csv", transform=ax.transAxes, ha="right", va="top",
            fontsize=7.5, color=ink2)
    for ax in axes:
        ax.set_xlabel("I_abs = E_AB − E_A − E_B + E_0  (eV, E-ππ*)", color=ink)
        ax.set_ylabel("I_ln k  (ln k, k in s⁻¹)", color=ink)
    fig.tight_layout()
    fig.savefig(path, dpi=200)


def main():
    index = load(ROOT / "data/averdunk_table1.csv")
    designs = analyze(index)
    unc = uncertainty_table(index, designs)
    RESULTS.mkdir(exist_ok=True)
    fields = []
    for r in unc:
        fields += [k for k in r if k not in fields]
    with (RESULTS / "pilot_uncertainty.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(unc)
    temp = temperature_artifact(index)
    with (RESULTS / "temperature_artifact.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(temp[0]))
        w.writeheader()
        w.writerows(temp)
    dep = square_dependence(index, designs)
    fc = fourth_corner(index, designs)
    import json
    (RESULTS / "pilot_summary.json").write_text(json.dumps(dict(square_dependence=dep, fourth_corner=fc), indent=2, ensure_ascii=False))
    return unc, temp, dep, fc


if __name__ == "__main__":
    unc, temp, dep, fc = main()
    print(dep)
    print({k: v for k, v in fc.items() if not isinstance(v, dict)})
    for r in temp:
        print(r)
