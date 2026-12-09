"""Rate models, free energies and cycle algebra for the DFT pilot.

Pure NumPy; no ORCA needed. Conventions follow the repo:
  ln k in s^-1, energies in kJ/mol unless the name says kcal,
  I = sum_i c_i ln k_i with c = (+1, -1, -1, +1) over members (base, A, B, AB),
  which for the same-ring cycles equals (amine effect on the ring without F) - (amine effect on the ring with F),
  see case_study.ahmed_same_ring.

Rate channels for cis -> trans (Axelrod, Shakhnovich, Gomez-Bombarelli, ACS Cent. Sci. 2023, SI S4-S5):
  adiabatic S0 TS (rotation or inversion): Eyring, k = (kB T / h) exp(-dG_TS / RT), transmission 1;
  S0 -> T1 -> S0 via the MECPs (ISC):    k = k_ISC exp(-dG_X / RT), k_ISC = 1 / t_ISC, H_SO taken constant.
At equal free energy the two prefactors differ by ln(kB T / (h k_ISC)) ~ 3.4 at 298 K for t_ISC = 5 ps.
Because k_ISC is constant, it cancels in I when all four corners use the ISC channel; it does not cancel
when a corner switches channel. That is the quantitative content of the pathway-switch hypothesis.
"""
from __future__ import annotations

import numpy as np

H = 6.62607015e-34
KB = 1.380649e-23
R = 8.314462618
NA = 6.02214076e23
C_CM = 2.99792458e10  # speed of light, cm/s
AMU = 1.66053906660e-27
HARTREE_KJ = 2625.4996394799
KCAL = 4.184
ANG = 1e-10

T_ISC_PS = 5.0  # Axelrod SI S4: 4.2-5.8 ps across derivatives, nearly constant
T_ISC_RANGE_PS = (4.2, 5.8)

MASS = {"H": 1.00782503, "C": 12.0, "N": 14.00307401, "O": 15.99491462, "F": 18.99840316,
        "S": 31.97207117, "Cl": 34.96885268, "Br": 78.9183376}


def eyring_ln_k(dG_kJ, T=298.15):
    """ln k (s^-1) of an adiabatic channel, transmission coefficient 1."""
    return np.log(KB * T / H) - np.asarray(dG_kJ, float) * 1e3 / (R * T)


def k_isc(t_isc_ps=T_ISC_PS):
    return 1.0 / (t_isc_ps * 1e-12)


def isc_ln_k(dG_X_kJ, T=298.15, t_isc_ps=T_ISC_PS):
    """ln k of the ISC channel, k = k_ISC exp(-dG_X / RT) (Axelrod SI Eq. S17, H_SO constant)."""
    return np.log(k_isc(t_isc_ps)) - np.asarray(dG_X_kJ, float) * 1e3 / (R * T)


def prefactor_gap_ln(T=298.15, t_isc_ps=T_ISC_PS):
    """ln k(adiabatic) - ln k(ISC) at equal free energy of TS and crossing."""
    return np.log(KB * T / H) - np.log(k_isc(t_isc_ps))


def dS_eff_isc(T=298.15, t_isc_ps=T_ISC_PS, dS_X=0.0):
    """Effective Eyring activation entropy of an ISC-mediated reaction (Axelrod SI Eq. S28), J/mol/K."""
    return R * (np.log(H * k_isc(t_isc_ps) / (KB * T)) - 0.5) + dS_X


def total_ln_k(channel_ln_k):
    """Parallel channels add: ln sum_j k_j. Accepts a dict or a sequence; NaN channels are ignored."""
    v = np.asarray(list(channel_ln_k.values()) if isinstance(channel_ln_k, dict) else channel_ln_k, float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan
    m = v.max()
    return m + np.log(np.exp(v - m).sum())


def dominant_channel(channel_ln_k: dict):
    finite = {k: v for k, v in channel_ln_k.items() if np.isfinite(v)}
    return max(finite, key=finite.get) if finite else None


def corner_rates(dG_kJ: dict, T=298.15, t_isc_ps=T_ISC_PS, isc_shift_kJ=0.0):
    """dG_kJ: {'S0_rot': dG_TS, 'S0_inv': dG_TS, 'ISC': dG_X}; missing or NaN channels are skipped.
    isc_shift_kJ is added to dG_X (sensitivity test: Axelrod SI S6 reports that SF-TDDFT overestimates
    dG_eff - dG_TS by about 1.5 kcal/mol for azobenzene; pass -1.5 * KCAL to apply that correction)."""
    ch = {}
    for name, g in dG_kJ.items():
        if g is None or not np.isfinite(g):
            continue
        if name.upper().startswith("ISC"):
            ch[name] = float(isc_ln_k(g + isc_shift_kJ, T, t_isc_ps))
        else:
            ch[name] = float(eyring_ln_k(g, T))
    return dict(channels=ch, ln_k=total_ln_k(ch), dominant=dominant_channel(ch))


CYCLE_COEF = (1, -1, -1, 1)


def cycle_I(ln_k: dict, members, coef=CYCLE_COEF):
    """I = sum c_i ln k_i over members ordered (base, A, B, AB), the case_study.py order."""
    return float(sum(c * ln_k[m] for c, m in zip(coef, members)))


def ddG_from_I(I_ln_k, T=298.15):
    """Interaction free energy in kJ/mol: ddG = -RT I."""
    return -R * T * I_ln_k / 1e3


# ---------- thermochemistry (quasi-RRHO, Grimme 2012) ----------

def _moments(symbols, xyz_ang):
    m = np.array([MASS[s] for s in symbols]) * AMU
    x = np.asarray(xyz_ang, float) * ANG
    x = x - (m[:, None] * x).sum(0) / m.sum()
    I = np.zeros((3, 3))
    for mi, r in zip(m, x):
        I += mi * (np.dot(r, r) * np.eye(3) - np.outer(r, r))
    return m.sum(), np.linalg.eigvalsh(I)


def qrrho_G(E_el_hartree, freqs_cm, symbols, xyz_ang, T=298.15, cutoff_cm=50.0, sigma=1,
            p_pa=101325.0, mult=1, conc_molar=None):
    """Gibbs free energy (kJ/mol) of one non-linear species.

    Vibrations: harmonic ZPE and thermal energy; entropy interpolates harmonic and free-rotor
    entropies with w = 1 / (1 + (nu0/nu)^4) (Grimme, Chem. Eur. J. 2012, 18, 9955), nu0 = cutoff_cm.
    Axelrod used nu0 = 50 cm-1 (xTB default); Grimme's paper used 100 cm-1. Imaginary modes are
    dropped (pass the TS frequencies as printed; negatives are removed here). Rotations and
    translations are classical; standard state 1 atm unless conc_molar is given (then 1 mol/L)."""
    nu = np.asarray(freqs_cm, float)
    nu = nu[nu > 0]
    beta = 1 / (KB * T)
    hv = H * C_CM * nu
    zpe = 0.5 * hv.sum()
    e_vib = (hv / np.expm1(hv * beta)).sum()
    x = hv * beta
    s_harm = KB * (x / np.expm1(x) - np.log1p(-np.exp(-x)))
    mu = H / (8 * np.pi ** 2 * C_CM * nu)
    b_av = 1e-44
    mu_eff = mu * b_av / (mu + b_av)
    s_rotor = KB * (0.5 + np.log(np.sqrt(8 * np.pi ** 3 * mu_eff * KB * T / H ** 2)))
    w = 1 / (1 + (cutoff_cm / nu) ** 4)
    s_vib = (w * s_harm + (1 - w) * s_rotor).sum()
    mass, Ip = _moments(symbols, xyz_ang)
    q_trans_vol = KB * T / p_pa if conc_molar is None else 1 / (conc_molar * 1e3 * NA)
    s_trans = KB * (np.log((2 * np.pi * mass * KB * T / H ** 2) ** 1.5 * q_trans_vol) + 2.5)
    s_rot = KB * (np.log(np.sqrt(np.pi * np.prod(Ip)) / sigma * (8 * np.pi ** 2 * KB * T / H ** 2) ** 1.5) + 1.5)
    s_el = KB * np.log(mult)
    h_corr = zpe + e_vib + 4 * KB * T  # 3/2 trans + 3/2 rot + pV
    g_corr = h_corr - T * (s_vib + s_trans + s_rot + s_el)
    return E_el_hartree * HARTREE_KJ + g_corr * NA / 1e3


def ensemble_G(G_kJ, T=298.15):
    """Conformer-ensemble free energy, -RT ln sum exp(-G_i / RT), kJ/mol."""
    g = np.asarray(G_kJ, float)
    g = g[np.isfinite(g)]
    g0 = g.min()
    return g0 - R * T / 1e3 * np.log(np.exp(-(g - g0) * 1e3 / (R * T)).sum())


# ---------- pre-registered pathway classification ----------

ROT_THRESHOLDS = dict(s2_diradical=0.5, s2_closed=0.2, gap_diradical_kcal=3.0, gap_closed_kcal=5.0)


def classify_rotation(s2_bs, gap_st_kcal, crossings_both_sides, th=ROT_THRESHOLDS):
    """Character of the S0 rotational barrier top (CNNC ~ 90 deg).

    s2_bs: <S^2> of the broken-symmetry UKS singlet at the barrier top (0 = closed shell, ~1 = diradical).
    gap_st_kcal: E(T1) - E(S0) from SF-TDA at the same geometry.
    crossings_both_sides: True if T1 drops below S0 on both sides of the top along the scan.
    Thresholds were fixed before any production run (PLAN_ko.md, section 4); changing them needs a note."""
    if s2_bs >= th["s2_diradical"] or (gap_st_kcal <= th["gap_diradical_kcal"] and crossings_both_sides):
        return "diradicaloid (ISC-capable)"
    if s2_bs < th["s2_closed"] and gap_st_kcal >= th["gap_closed_kcal"] and not crossings_both_sides:
        return "closed-shell polar"
    return "ambiguous"
