"""Two-scaffold case study (session 3): Averdunk 2026 (4-hexyloxy azobenzene, MeCN, 20 °C) and
Ahmed 2017 same-ring cycles (4,4'-dimethoxy azobenzene, MeCN, 25 °C).

Every number comes from the transcribed primary tables in data/primary.
Averdunk thermal uncertainty uses the three SI replicates (SE of the mean of ln t1/2, Welch df);
Ahmed uncertainty uses the printed ± read as 1 sd. The ESI defines it as (max - min)/2 of the Arrhenius-extrapolated
tau (compounds 1-3, 5, 9) or as the standard error of one exponential fit (4, 6, 7); neither is a replicate SD.
Optical uncertainty is not reported in either source; only the integer-nm rounding floor is given.

Output: results/case_study_cycles.csv
"""
from math import log, sqrt

import numpy as np
import pandas as pd
from scipy import stats

from match_cycles import RESULTS
from normalize_sources import HC
from primary_audit import PRIMARY, Z90, cycle, kuntze_corrected, write

ROUND_SD_NM = 1 / sqrt(12)  # integer-nm rounding, per corner


def averdunk_table():
    A = pd.read_csv(PRIMARY / "averdunk2026_SI_tableS3.csv").set_index("compound")
    K = pd.read_csv(PRIMARY.parent / "averdunk_table1.csv").set_index("id")
    reps = A[["t_half_h_rep1", "t_half_h_rep2", "t_half_h_rep3"]].to_numpy(float)
    A["lnt_mean"] = np.log(reps).mean(axis=1)
    A["lnt_se"] = np.log(reps).std(axis=1, ddof=1) / sqrt(3)
    A["lambda_nm"] = K.loc[A.index, "lambda_nm"].astype(float)
    return A


def averdunk_cycle(A, members, coeffs):
    """I_ln k = sum c * ln k with ln k = ln ln2 - ln t; constants cancel because sum(c) = 0."""
    I = -sum(c * A.loc[m, "lnt_mean"] for c, m in zip(coeffs, members))
    var = [(c * A.loc[m, "lnt_se"]) ** 2 for c, m in zip(coeffs, members)]
    se = sqrt(sum(var))
    df = sum(var) ** 2 / sum(v ** 2 / 2 for v in var)
    half = stats.t.ppf(0.975, df) * se
    temps = {A.loc[m, "temperature_C"] for m in members}
    I_abs = sum(c * HC / A.loc[m, "lambda_nm"] for c, m in zip(coeffs, members))
    sd_round = ROUND_SD_NM * sqrt(sum((c * HC / A.loc[m, "lambda_nm"] ** 2) ** 2 for c, m in zip(coeffs, members)))
    thermal_ok = len(temps) == 1
    return dict(I_ln_k=I if thermal_ok else np.nan, se_I_ln_k=se if thermal_ok else np.nan,
                welch_df=df if thermal_ok else np.nan,
                ci95_lo=I - half if thermal_ok else np.nan, ci95_hi=I + half if thermal_ok else np.nan,
                p_two_sided=2 * stats.t.sf(abs(I / se), df) if thermal_ok else np.nan,
                thermal_temperature_C="/".join(str(t) for t in sorted(temps)),
                I_abs_eV=I_abs, sd_I_abs_rounding_floor=sd_round, upper90_I_abs_rounding=abs(I_abs) + Z90 * sd_round)


POSITIONS = {"o": ["4b", "4c", "4d", "4e"], "m": ["4f", "4g", "4h", "4i"], "p": ["4j", "4k", "4l", "4m"]}
GROUPS = ["Me", "Et", "iPr", "tBu"]


def averdunk_designs():
    """Two-site cycles (symmetric, coefficient -2) and position x group squares (one substituent per molecule)."""
    out = [("two-site symmetric", "3,5-diMe: m-Me x m'-Me", ["4a", "4f", "4p"], [1, -2, 1]),
           ("two-site symmetric", "2,6-diMe: o-Me x o'-Me", ["4a", "4b", "4n"], [1, -2, 1])]
    pos = list(POSITIONS)
    for i, p1 in enumerate(pos):
        for p2 in pos[i + 1:]:
            for a in range(4):
                for b in range(a + 1, 4):
                    m = [POSITIONS[p1][a], POSITIONS[p1][b], POSITIONS[p2][a], POSITIONS[p2][b]]
                    out.append(("position x group square", f"{GROUPS[a]}->{GROUPS[b]} at {p1} vs {p2}", m, [1, -1, -1, 1]))
    return out


AHMED_SAME_RING = [("C04", "pyr", ["2-F", "2-pyr1", "1-F", "1-pyr"]),
                   ("", "pip", ["2-F", "2-pip1", "1-F", "1-pip"]),
                   ("", "dma", ["2-F", "2-dma1", "1-F", "1-dma"])]


def ahmed_same_ring(K=None):
    """Same-ring two-site cycles: site 1 = R1 (F -> amine), site 2 = R2 (F -> H).
    I_ln k = (amine effect with R2 = H) - (amine effect with R2 = F), each as ln(tau_F / tau_amine)."""
    K = kuntze_corrected() if K is None else K
    rows = []
    for cid, x, mem in AHMED_SAME_RING:
        base, A, B, AB = mem
        c = cycle(K, mem, [1, -1, -1, 1], "lambda1_nm")
        eff_H = log(K.loc[B, "tau_s"] / K.loc[AB, "tau_s"])  # 1-F -> 1-x
        eff_F = log(K.loc[base, "tau_s"] / K.loc[A, "tau_s"])  # 2-F -> 2-x1
        lo = c["I_ln_k"] - log(1 + 150 / 430)  # base at +1 printed ±
        hi = c["I_ln_k"] - log(1 - 150 / 430)  # base at -1 printed ±
        rows.append(dict(case="Ahmed/Kuntze same-ring", design="two-site", cycle=cid or f"same-ring F->{x} x F->H",
                         members=";".join(mem), sources=";".join(K.loc[m, "tau_source"] for m in mem),
                         I_ln_k=c["I_ln_k"], sd_I_ln_k_printed_pm=c["sd_I_ln_k_reported_pm"],
                         sd_I_ln_k_esi_pm=c["sd_I_ln_k_esi_pm"], n_corners_with_pm=c["n_corners_with_pm"],
                         n_corners_extrapolated_ahmed=c["n_corners_extrapolated_ahmed"], I_ln_k_base_minus1pm=hi, I_ln_k_base_plus1pm=lo,
                         amine_effect_ring_H=eff_H, amine_effect_ring_F=eff_F,
                         I_abs_eV=c["I_abs_eV"], sd_I_abs_rounding_floor=c["sd_I_abs_per_nm"] / sqrt(12),
                         upper90_I_abs_rounding=c["upper90_I_abs_at_rounding"],
                         thermal_temperature_C="25 (Ahmed 1, 5, 9 from 50/60/70 °C, Ahmed 3 from 60/65/70 °C)"))
    return rows


def main():
    A = averdunk_table()
    rows = []
    for design, name, mem, co in averdunk_designs():
        rows.append(dict(case="Averdunk", design=design, cycle=("C01 " if name.startswith("3,5") else "") + name,
                         members=";".join(mem), **averdunk_cycle(A, mem, co)))
    rows += ahmed_same_ring()
    write(RESULTS / "case_study_cycles.csv", rows)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    D = main()
    pd.set_option("display.width", 250)
    cols = ["case", "cycle", "I_ln_k", "se_I_ln_k", "welch_df", "ci95_lo", "ci95_hi", "sd_I_ln_k_printed_pm",
            "amine_effect_ring_H", "amine_effect_ring_F", "I_abs_eV", "upper90_I_abs_rounding"]
    print(D[cols].round(3).to_string())
    sq = D[D.design == "position x group square"]
    print("squares:", len(sq), "thermal", sq.I_ln_k.min().round(3), sq.I_ln_k.max().round(3),
          "CI excludes 0:", int(((sq.ci95_lo > 0) | (sq.ci95_hi < 0)).sum()),
          "optical |I| max", sq.I_abs_eV.abs().max().round(3))
