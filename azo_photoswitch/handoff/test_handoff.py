"""Tests for the DFT hand-off package. Run from azo_photoswitch/:  python -m pytest -q handoff/test_handoff.py
Synthetic numbers below exist only to test the algebra and the parsers (CLAUDE.md: 합성 예시는 테스트에만)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "dft"))
sys.path.insert(0, str(HERE.parent))

import rates  # noqa: E402
from orca_parse import assign_s0_t1, extxyz_frame, mecp_forces, read_engrad, summary, FORCE_EV_ANG  # noqa: E402


def test_cycles_match_case_study():
    from molecules import build
    M, C = build()
    I = C.set_index("cycle").I_ln_k_exp
    cs = pd.read_csv(HERE.parent / "results" / "case_study_cycles.csv")
    ahmed = cs[cs.case == "Ahmed/Kuntze same-ring"].set_index("cycle").I_ln_k
    assert I["C04"] == pytest.approx(ahmed["C04"], abs=1e-9)
    assert I["same-ring pip"] == pytest.approx(ahmed["same-ring F->pip x F->H"], abs=1e-9)
    assert I["same-ring dma"] == pytest.approx(ahmed["same-ring F->dma x F->H"], abs=1e-9)
    assert I["C04"] == pytest.approx(7.413, abs=1e-3)
    assert set(M[M.stage == "P"].label) == {"1-F", "2-F", "1-pyr", "2-pyr1", "1-pip", "2-pip1", "1-dma", "2-dma1"}


def test_committed_tables_are_current():
    from molecules import build
    M, C = build()
    Mc = pd.read_csv(HERE / "dft" / "molecules.csv")
    Cc = pd.read_csv(HERE / "dft" / "cycles.csv")
    assert list(Mc.label) == list(M.label)
    np.testing.assert_allclose(Cc.I_ln_k_exp, C.I_ln_k_exp, rtol=1e-5)


def test_isc_entropy_and_prefactor_gap():
    assert rates.dS_eff_isc(298.15, 5.0) == pytest.approx(-32.7, abs=0.1)
    assert rates.dS_eff_isc(298.15, 4.2) == pytest.approx(-31.3, abs=0.1)
    assert rates.prefactor_gap_ln(298.15, 5.0) == pytest.approx(3.43, abs=0.01)


def _channels(dG):
    return {lab: rates.corner_rates(d)["ln_k"] for lab, d in dG.items()}


MEM = ["2-F", "2-pyr1", "1-F", "1-pyr"]


def test_constant_kisc_cancels_in_I():
    # all corners on the ISC channel: I = -dddG_X / RT for any t_ISC
    dG = {"2-F": 110.0, "2-pyr1": 104.0, "1-F": 103.0, "1-pyr": 85.0}
    dddG = dG["2-F"] - dG["2-pyr1"] - dG["1-F"] + dG["1-pyr"]
    for t in (4.2, 5.0, 5.8):
        ln_k = {m: float(rates.isc_ln_k(g, t_isc_ps=t)) for m, g in dG.items()}
        assert rates.cycle_I(ln_k, MEM) == pytest.approx(-dddG * 1e3 / (rates.R * 298.15))


def test_channel_switch_adds_prefactor_gap():
    # additive free energies (dddG = 0); the amine-only corner reaches its TS adiabatically instead of via ISC
    dG = {"2-F": {"ISC": 110.0}, "2-pyr1": {"ISC": 104.0}, "1-F": {"ISC": 103.0}, "1-pyr": {"S0_rot": 97.0}}
    I = rates.cycle_I(_channels(dG), MEM)
    assert I == pytest.approx(rates.prefactor_gap_ln(), abs=1e-9)


def test_total_rate_is_sum_of_channels():
    r = rates.corner_rates({"ISC": 100.0, "S0_rot": 100.0, "S0_inv_a": np.nan})
    k = np.exp(rates.isc_ln_k(100.0)) + np.exp(rates.eyring_ln_k(100.0))
    assert r["ln_k"] == pytest.approx(np.log(k))
    assert r["dominant"] == "S0_rot"


def test_ddG_sign():
    assert rates.ddG_from_I(7.413) == pytest.approx(-18.38, abs=0.01)


def test_qrrho_limits():
    sym = ["C", "H", "H", "H", "H"]
    X = np.array([[0, 0, 0], [0.63, 0.63, 0.63], [-0.63, -0.63, 0.63], [-0.63, 0.63, -0.63], [0.63, -0.63, -0.63]])
    hi = [1500.0] * 9
    g1 = rates.qrrho_G(0.0, hi, sym, X)
    g2 = rates.qrrho_G(0.0, hi + [-500.0], sym, X)  # imaginary mode dropped
    assert g1 == pytest.approx(g2)
    # a 10 cm-1 mode: harmonic entropy diverges, quasi-RRHO caps it, so G with cutoff is higher than with cutoff 0
    lo = hi[:-1] + [10.0]
    assert rates.qrrho_G(0.0, lo, sym, X, cutoff_cm=100) > rates.qrrho_G(0.0, lo, sym, X, cutoff_cm=1e-6)
    # methane ZPE at these frequencies: 0.5 h c sum(nu) N_A
    zpe = 0.5 * rates.H * rates.C_CM * sum(hi) * rates.NA / 1e3
    assert zpe == pytest.approx(80.7, abs=0.1)


def test_ensemble_G():
    assert rates.ensemble_G([0.0, 0.0]) == pytest.approx(-rates.R * 298.15 * np.log(2) / 1e3)


def test_classify_rotation():
    assert rates.classify_rotation(0.9, 1.0, True).startswith("diradicaloid")
    assert rates.classify_rotation(0.05, 12.0, False) == "closed-shell polar"
    assert rates.classify_rotation(0.3, 4.0, False) == "ambiguous"


def test_assign_s0_t1():
    st = [(1, -0.010, 1.02), (2, 0.004, 0.12), (3, 0.020, 2.05), (4, 0.080, 0.30)]
    a = assign_s0_t1(st)
    # spin-contaminated lowest singlet: kept as S0 but flagged (Axelrod discarded <S^2> > 1)
    assert (a["S0_root"], a["T1_root"], a["S0_ok"], a["T1_ok"]) == (1, 3, False, True)
    st = [(1, 0.000, 0.10), (2, 0.010, 2.02), (3, 0.050, 0.20)]
    a = assign_s0_t1(st)
    assert (a["S0_root"], a["T1_root"], a["S0_ok"], a["T1_ok"]) == (1, 2, True, True)


def test_summary_regex(tmp_path):
    txt = ("Expectation value of <S**2>     :     2.012345\n"
           "SPIN-FLIP TDA EXCITED STATES\n"
           "STATE  1:  E=   0.000123 au      0.003 eV       27.0 cm**-1 <S**2> =   0.150000\n"
           "STATE  2:  E=   0.004567 au      0.124 eV     1002.3 cm**-1 <S**2> =   2.010000\n"
           "STATE  3:  E=   0.050000 au      1.361 eV    10973.7 cm**-1 <S**2> =   0.400000\n"
           "FINAL SINGLE POINT ENERGY      -570.123456789\n"
           "VIBRATIONAL FREQUENCIES\n   0:         0.00 cm**-1\n   6:      -350.12 cm**-1 ***imaginary mode***\n"
           "   7:        25.40 cm**-1\nNORMAL MODES\n"
           "Magnitude (Debye)      :      4.56789\n****ORCA TERMINATED NORMALLY****\n")
    p = tmp_path / "x.out"
    p.write_text(txt)
    row, f = summary(p)
    assert row["E_final"] == pytest.approx(-570.123456789)
    assert row["n_imag"] == 1 and row["lowest_freq"] == pytest.approx(-350.12)
    assert row["S0_root"] == 1 and row["T1_root"] == 2
    assert row["gap_T1_S0_kcal"] == pytest.approx((0.004567 - 0.000123) * 627.5095, rel=1e-4)
    assert row["dipole_D"] == pytest.approx(4.56789) and row["normal"]


def test_engrad_and_extxyz(tmp_path):
    txt = ("#\n# Number of atoms\n#\n 2\n#\n# energy\n#\n -1.0\n#\n# gradient\n#\n"
           " 0.0\n 0.0\n 0.01\n 0.0\n 0.0\n -0.01\n#\n# coords\n#\n 1 0.0 0.0 0.0\n 1 0.0 0.0 1.4\n")
    p = tmp_path / "h2.engrad"
    p.write_text(txt)
    g = read_engrad(p)
    assert g["symbols"] == ["H", "H"] and g["xyz"][1, 2] == pytest.approx(1.4 * 0.529177210903)
    fr = extxyz_frame(g["symbols"], g["xyz"], g["energy"], g["gradient"], dict(label="t", state="S0"))
    assert f"{-0.01 * FORCE_EV_ANG:14.8f}".strip() in fr and "energy=-27.21138" in fr


def test_mecp_forces():
    rng = np.random.default_rng(0)
    Fs, Ft = rng.normal(size=(5, 3)), rng.normal(size=(5, 3))
    F = mecp_forces(0.0, 0.0, Fs, Ft)
    assert abs(F.ravel() @ (Ft - Fs).ravel()) < 1e-10  # on the seam: no force along the gap gradient
    F2 = mecp_forces(1.0, 1.0, Fs, Fs)  # equal forces: falls back to the mean force
    np.testing.assert_allclose(F2, Fs)


def test_geometry_and_templates():
    pytest.importorskip("rdkit")
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from geometry import core_indices, descriptors
    from make_inputs import render
    mol = Chem.AddHs(Chem.MolFromSmiles("COc1cc(F)c(c(N9CCCC9)c1)N=Nc1ccc(OC)cc1"))
    idx = core_indices(mol)
    assert len(idx["amines"]) == 1
    AllChem.EmbedMolecule(mol, randomSeed=1)
    d = descriptors(mol.GetConformer().GetPositions(), idx)
    assert 100 < d["CNN_a"] < 140 and 0 <= d["omega_CCNN_a"] <= 90 and 300 < d["amine0_angle_sum"] <= 360.01
    txt = render("scan_rot_bs", "seed.xyz", idx=idx)
    assert "D " + " ".join(map(str, idx["CNNC"])) in txt and "122.0 C" in txt and "* xyzfile 0 3 seed.xyz" in txt
    assert "SF true" in render("sf_sp", "g.xyz", idx=idx, iroot=2) and "IRoot 2" in render("sf_sp", "g.xyz", idx=idx, iroot=2)


def test_analyze_gate():
    from analyze import cycles_vs_exp, gate_G2
    cycles = pd.read_csv(HERE / "dft" / "cycles.csv")
    rows = []
    for lab, isc in {"1-F": 103, "2-F": 109, "2-pyr1": 104, "2-pip1": 109, "1-pip": 99, "2-dma1": 107}.items():
        rows.append(dict(label=lab, channel="ISC", dG_kJ=isc))
    rows += [dict(label="1-pyr", channel="S0_rot", dG_kJ=82.0), dict(label="1-dma", channel="S0_rot", dG_kJ=88.0)]
    D = cycles_vs_exp(pd.DataFrame(rows), cycles)
    g = gate_G2(D)
    assert g == dict(sign=True, pip_smallest=True, passed=True)
    ref = D[(D.cycle == "C04") & (D.t_isc_ps == 5.0) & (D.isc_shift_kcal == 0.0)].iloc[0]
    assert np.isnan(ref.I_ln_k_isc_only)  # 1-pyr has no ISC channel in this synthetic table
