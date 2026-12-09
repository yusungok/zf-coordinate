"""Tests for unit handling, structure mapping, symmetry-aware design enumeration and error propagation.
Synthetic structures/values appear only here."""
import unittest
from math import isclose, log, sqrt

import numpy as np

from azo_map import contexts, map_azo
from match_cycles import contrast_rank, evaluate
from normalize_sources import averdunk_smiles, classify_duplicate, ln_k_from_half_life, parse_solvent


class Units(unittest.TestCase):
    def test_half_life_units(self):
        self.assertTrue(isclose(ln_k_from_half_life(1.0, "h"), ln_k_from_half_life(3600.0, "s")))
        self.assertTrue(isclose(ln_k_from_half_life(log(2), "s"), 0.0, abs_tol=1e-12))
        with self.assertRaises(ValueError):
            ln_k_from_half_life(0.0, "s")

    def test_solvent_temperature_and_rt(self):
        self.assertEqual(parse_solvent("MeCN at 60C"), ("MeCN", 60.0, "solvent_field"))
        solv, temp, status = parse_solvent("DMSO, RT")
        self.assertEqual((solv, temp), ("DMSO", ""))
        self.assertIn("RT", status)  # RT is never converted to 25 °C
        self.assertEqual(parse_solvent(float("nan"))[0], "미기재")

    def test_duplicate_unit_conflict(self):
        k = log(log(2) / 100.0)
        mk = lambda v: dict(property="ln_k", value_norm=v, value_orig="", meas_id="G")
        self.assertEqual(classify_duplicate(mk(k), [mk(k)])[0], "same value")
        self.assertIn("x60", classify_duplicate(mk(k - log(60)), [mk(k)])[0])
        self.assertIn("x3600", classify_duplicate(mk(k + log(3600)), [mk(k)])[0])


class Structure(unittest.TestCase):
    def test_averdunk_smiles_positions(self):
        self.assertEqual(map_azo(averdunk_smiles("2;6-Me"))["inchikey"],
                         map_azo("CCCCCCOc1ccc(cc1)N=Nc1c(C)cccc1C")["inchikey"])
        self.assertNotEqual(map_azo(averdunk_smiles("2;4;6-Me"))["inchikey"],
                            map_azo(averdunk_smiles("3;5-Me"))["inchikey"])

    def test_identity_ignores_azo_stereo(self):
        self.assertEqual(map_azo("c1ccccc1/N=N/c1ccc(C)cc1")["inchikey"], map_azo("c1ccccc1N=Nc1ccc(C)cc1")["inchikey"])

    def test_flags(self):
        self.assertIn("cyclic_azo_inverted_stability", map_azo("C1Cc2ccccc2N=Nc2ccccc21")["flags"])
        self.assertIn("azo_hydrazone_tautomer_possible", map_azo("Oc1ccc(N=Nc2ccccc2)cc1")["flags"])
        self.assertNotIn("azo_hydrazone_tautomer_possible", map_azo("CN(C)c1ccc(N=Nc2ccccc2)cc1")["flags"])
        self.assertIn("salt_or_charged", map_azo("C[n+]1ccc(N=Nc2ccccc2)cc1.[Cl-]")["flags"])

    def test_single_site_context_is_symmetry_invariant(self):
        a = {c[1] for c in contexts(map_azo("Cc1ccccc1N=Nc1ccccc1")) if c[0] == 1 and c[2] == ("*C",)}
        b = {c[1] for c in contexts(map_azo("c1ccccc1N=Nc1cccc(C)c1".replace("cccc(C)c1", "c(C)cccc1"))) if c[0] == 1 and c[2] == ("*C",)}
        self.assertEqual(a, b)

    def test_symmetric_two_site_context(self):
        ctx = [c for c in contexts(map_azo("Cc1cc(C)cc(N=Nc2ccccc2)c1")) if c[0] == 2 and c[2] == ("*C", "*C")]
        self.assertTrue(ctx and ctx[0][4])  # 3,5 pair is label-exchange symmetric -> 3-structure cycle


class Designs(unittest.TestCase):
    def test_symmetric_coefficient_and_rank(self):
        d = [dict(members=["0", "A", "A", "AB"], coeffs=[1, -1, -1, 1])]
        self.assertEqual(contrast_rank(d), 1)
        squares = [dict(members=[a, b, c, e], coeffs=[1, -1, -1, 1]) for a, b, c, e in
                   [("pg", "qg", "ph", "qh"), ("pg", "qg", "pi", "qi"), ("ph", "qh", "pi", "qi")]]
        self.assertEqual(contrast_rank(squares), 2)  # third square = difference of the first two

    def test_evaluate_requires_shared_condition(self):
        from collections import defaultdict
        vals = {"T2": {"ln_k": defaultdict(dict)}}
        for m, v in zip("0ABX", (0.0, 1.0, 2.0, 3.5)):
            vals["T2"]["ln_k"][m][("d", "MeCN")] = [(v, m)]
        res = evaluate(["0", "A", "B", "X"], [1, -1, -1, 1], vals, "T2", "ln_k")
        self.assertAlmostEqual(res[0], 0.5)
        vals["T2"]["ln_k"]["X"] = {("d", "DMSO"): [(3.5, "X")]}
        self.assertIsNone(evaluate(["0", "A", "B", "X"], [1, -1, -1, 1], vals, "T2", "ln_k"))


class PilotStats(unittest.TestCase):
    def test_minus_two_coefficient(self):
        from pilot_stats import design_vectors, sigma_ln_k
        from run_pilot import ROOT, analyze, load
        index = load(ROOT / "data/averdunk_table1.csv")
        sym = next(d for d in analyze(index) if d["design"] == "symmetric_3_5_Me")
        coef = design_vectors(index, sym)
        self.assertEqual(coef["4f"], -2)
        expected = ((1.6 / 77.8) ** 2 + 4 * (4.1 / 101.8) ** 2 + (0.8 / 74.8) ** 2) ** 0.5
        self.assertAlmostEqual(sigma_ln_k(index, coef), expected, places=10)

    def test_square_rank_six(self):
        from pilot_stats import square_dependence
        from run_pilot import ROOT, analyze, load
        index = load(ROOT / "data/averdunk_table1.csv")
        self.assertEqual(square_dependence(index, analyze(index))["rank"], 6)


class OpticalModel(unittest.TestCase):
    def test_substituent_classes_and_site_relation(self):
        from optical_residual_model import site_relation, sub_class
        self.assertEqual([sub_class(s) for s in ("H", "*F", "*N1CCCC1", "*OC", "*C#N", "*C(=O)OCC", "*CC")],
                         ["H", "halogen", "N_donor", "O_donor", "acceptor", "acceptor", "alkyl"])
        self.assertEqual(site_relation("[1*]c1ccc(N=Nc2ccc([2*])cc2)cc1")[0], "cross_ring")
        self.assertEqual(site_relation("[1*]c1cc([2*])cc(N=Nc2ccccc2)c1")[0], "same_ring")

    def test_ridge_zero_penalty_limit_recovers_mean(self):
        import numpy as np
        from optical_residual_model import ridge_fit_predict
        X = np.zeros((5, 2))
        y = np.arange(5.0)
        self.assertTrue(np.allclose(ridge_fit_predict(X, y, np.zeros((2, 2)), 1.0), 2.0))


class SourceAudit(unittest.TestCase):
    """Session 2 audit: recomputed from value_orig/unit_orig, must agree with the session 1 cycle table."""

    @classmethod
    def setUpClass(cls):
        from source_audit import corner_audit, cycle_audit, load_rows
        cls.rows = load_rows()
        cls.corners, cls.c04 = corner_audit(cls.rows)
        cls.cycles = {r["cycle_id"]: r for r in cycle_audit(cls.rows)}

    def test_c04_matches_closed_form(self):
        self.assertAlmostEqual(self.c04["I_ln_k"], log(259200 * 150480 / (15.192 * 1548000)), places=9)
        self.assertAlmostEqual(self.c04["I_abs_eV"], 1239.841984 * (1 / 340 - 1 / 335 - 1 / 357 + 1 / 350), places=9)
        self.assertFalse(any(c["in_unit_conflict_7"] for c in self.corners))

    def test_agrees_with_session1_table(self):
        import pandas as pd
        from match_cycles import RESULTS
        D = pd.read_csv(RESULTS / "distinct_cycles.csv", keep_default_na=False).set_index("cycle_id")
        for cid, r in self.cycles.items():
            self.assertAlmostEqual(r["I_ln_k"], float(D.loc[cid, "I_ln_k"]), places=4)
            self.assertAlmostEqual(r["I_abs_eV"], float(D.loc[cid, "I_abs_eV"]), places=4)

    def test_rounding_floor_and_hour_grid(self):
        from source_audit import is_hour_grid
        self.assertAlmostEqual(self.c04["sd_I_abs_rounding_floor"] * 12 ** 0.5, self.c04["sd_I_abs_per_nm"], places=12)
        self.assertTrue(is_hour_grid(15.192) and is_hour_grid(150480.0))
        self.assertFalse(is_hour_grid(log(2) / 7.70164e-06))

    def test_c04_corners_invisible_to_conflict_screen(self):
        from source_audit import unit_detectability
        u = unit_detectability(self.rows)
        cov = [r for r in u if r["check"] == "cross_dataset_coverage"]
        self.assertEqual(len(cov), 4)
        self.assertFalse(any(r["conflict_screen_possible"] for r in cov))
        ab = next(r for r in cov if r["corner"] == "AB")
        self.assertAlmostEqual(ab["I_ln_k_if_this_corner_x3600"], self.c04["I_ln_k"] - log(3600), places=9)
        a = next(r for r in cov if r["corner"] == "A")
        self.assertAlmostEqual(a["I_ln_k_if_this_corner_x60"], self.c04["I_ln_k"] + log(60), places=9)

    def test_averdunk_symmetric_cycle(self):
        from source_audit import averdunk_crosscheck
        av = {r["quantity"]: r["value"] for r in averdunk_crosscheck()}
        self.assertAlmostEqual(av["I_ln_k (3,5-diMe, base 4a, A 4f x2, AB 4p)"], 0.577061, places=5)
        self.assertAlmostEqual(av["sd if ± = 1 sd of t1/2"], 0.08382, places=5)


class PrimaryAudit(unittest.TestCase):
    """Session 2b: cycles recomputed from transcribed primary tables (data/primary)."""

    @classmethod
    def setUpClass(cls):
        from primary_audit import (averdunk_replicates, corner_audit, kuntze_corrected, load_ahmed, load_gaur,
                                   load_knie, load_kuntze)
        cls.K_printed, cls.A, cls.G, cls.N = load_kuntze(), load_ahmed(), load_gaur(), load_knie()
        cls.K = kuntze_corrected(cls.K_printed, cls.A)
        cls.corners = corner_audit(cls.K, cls.G, cls.N)
        cls.reps, cls.summ = averdunk_replicates()

    def test_time_parsing(self):
        from primary_audit import parse_time
        self.assertEqual(parse_time("5h"), (18000.0, 1800.0))
        self.assertEqual(parse_time("0.4 s"), (0.4, 0.05))
        self.assertEqual(parse_time("112.3 d")[0], 112.3 * 86400)

    def test_structures_match_curated_rows_except_b052(self):
        bad = [(c["cycle"], c["curated_row"]) for c in self.corners if c.get("structure_match") is not True]
        self.assertEqual(sorted(set(r for _, r in bad)), ["B052"])

    def test_c04_and_c07_from_primary(self):
        from primary_audit import cycle
        c04_printed = cycle(self.K_printed, ["2-F", "2-pyr1", "1-F", "1-pyr"], [1, -1, -1, 1], "lambda1_nm")
        self.assertAlmostEqual(c04_printed["I_ln_k"], log(72 * 42 * 3600 / (60 * 15)), places=9)
        c04 = cycle(self.K, ["2-F", "2-pyr1", "1-F", "1-pyr"], [1, -1, -1, 1], "lambda1_nm")
        self.assertAlmostEqual(c04["I_ln_k"], log(72 * 41.8 * 3600 / (430 * 15.2)), places=9)
        self.assertAlmostEqual(c04["sd_I_ln_k_reported_pm"],
                               sqrt((150 / 430) ** 2 + (8 / 72) ** 2 + (1.3 / 41.8) ** 2 + (0.1 / 15.2) ** 2), places=9)
        G2 = self.G.assign(lambda1_nm=self.G.lambda1_nm_E.astype(float))
        c07 = cycle(G2, ["3c", "3a", "3d", "3b"], [1, -1, -1, 1], "lambda1_nm")
        self.assertAlmostEqual(c07["I_ln_k"], log(5 * 14.6 * 60 / (161 * 56)), places=9)

    def test_kuntze_swaps_2f_3f_against_ahmed(self):
        from primary_audit import kuntze_vs_ahmed
        rows = {r["kuntze_label"]: r for r in kuntze_vs_ahmed(self.K_printed, self.A)}
        self.assertEqual(sorted(l for l, r in rows.items() if not r["tau_agrees"]), ["2-F", "3-F"])
        self.assertEqual(rows["2-F"]["kuntze_tau_equals_ahmed_of"], "3-F")
        self.assertEqual(rows["3-F"]["kuntze_tau_equals_ahmed_of"], "2-F")
        self.assertFalse(rows["3-F"]["lambda1_agrees"])
        # every Ahmed compound has the structure of the Kuntze row it replaces (asserted inside kuntze_corrected)
        self.assertEqual(self.K.loc["2-F", "tau_s"], 430 * 3600.0)

    def test_c02_c05_c06_from_primary(self):
        from primary_audit import cycle
        c02 = cycle(self.K, ["3-F", "3-pyr1", "1-F", "1-pyr"], [1, -1, -1, 1], "lambda1_nm")
        self.assertAlmostEqual(c02["I_ln_k"], log(258 * 41.8 * 3600 / (60.2 * 3600 * 15.2)), places=9)
        self.assertAlmostEqual(c02["I_abs_eV"], 1239.841984 * (1 / 359 - 1 / 344 - 1 / 357 + 1 / 340), places=9)
        c05 = cycle(self.N, ["F2-asym", "F2-ester-1", "F2-ester-2", "F2-diester"], [1, -1, -1, 1], "lambda1_nm")
        self.assertAlmostEqual(c05["I_ln_k"], log(7 * 21 / (25 * 8)), places=9)
        c06 = cycle(self.N, ["F4", "F4-ester", "F4-diester"], [1, -2, 1], "lambda1_nm")
        self.assertAlmostEqual(c06["I_ln_k"], log(30 ** 2 / (92 * 15)), places=9)
        # Griffiths k is ln2 / (Knie t1/2 in h * 3600) for every corner of C05/C06
        knie = [c for c in self.corners if c["cycle"] in ("C05", "C06")]
        self.assertEqual(len(knie), 7)
        for c in knie:
            self.assertAlmostEqual(c["ratio_curated_over_primary"], 1.0, places=5)

    def test_ahmed_esi_matches_table1(self):
        from primary_audit import ahmed_esi_check
        rows = ahmed_esi_check(self.A)
        self.assertEqual(len(rows), 8)
        for r in rows:
            self.assertTrue(r["tau_within_last_digit"], r["kuntze_label"])
            self.assertGreaterEqual(r["printed_pm_over_esi_pm"], 1.0)  # printed ± is the ESI ± rounded up
        extrap = sorted(r["ahmed_compound"] for r in rows if r["method"].startswith("Arrhenius"))
        self.assertEqual(extrap, ["1", "2", "3", "5", "9"])
        # compound 5 (1-pip) is extrapolated although Table 1 prints no footnote a
        five = next(r for r in rows if r["ahmed_compound"] == "5")
        self.assertFalse(five["table1_footnote_a"])

    def test_averdunk_sigma_is_population_sd(self):
        for r in self.reps:
            self.assertAlmostEqual(r["sd_ddof0"], r["sigma_printed"], delta=0.011)
        self.assertAlmostEqual(self.summ["I_ln_k_from_replicates"], 0.5753, places=4)
        bad = sorted(r["compound"] for r in self.reps if not r["table1_consistent"])
        self.assertEqual(bad, ["4e", "4g", "4j", "4q"])


class CaseStudy(unittest.TestCase):
    """Session 3: two-scaffold case study (Averdunk replicates, Ahmed/Kuntze same-ring cycles)."""

    @classmethod
    def setUpClass(cls):
        from case_study import averdunk_cycle, averdunk_designs, averdunk_table, ahmed_same_ring
        cls.A = averdunk_table()
        cls.cyc = {name: averdunk_cycle(cls.A, m, c) for _, name, m, c in averdunk_designs()}
        cls.designs = averdunk_designs()
        cls.ahmed = ahmed_same_ring()

    def test_c01_matches_replicate_audit(self):
        from primary_audit import averdunk_replicates
        _, summ = averdunk_replicates()
        c01 = self.cyc["3,5-diMe: m-Me x m'-Me"]
        self.assertAlmostEqual(c01["I_ln_k"], summ["I_ln_k_from_replicates"], places=12)
        self.assertAlmostEqual(c01["se_I_ln_k"], summ["se_mean_based"], places=12)

    def test_design_counts_and_temperature_guard(self):
        kinds = [d[0] for d in self.designs]
        self.assertEqual(kinds.count("position x group square"), 18)
        self.assertEqual(kinds.count("two-site symmetric"), 2)
        two6 = self.cyc["2,6-diMe: o-Me x o'-Me"]
        self.assertTrue(np.isnan(two6["I_ln_k"]))
        self.assertEqual(two6["thermal_temperature_C"], "20/40")
        self.assertAlmostEqual(two6["I_abs_eV"], 1239.841984 * (1 / 347 - 2 / 351 + 1 / 329), places=9)

    def test_ahmed_interaction_is_difference_of_amine_effects(self):
        for r in self.ahmed:
            self.assertAlmostEqual(r["I_ln_k"], r["amine_effect_ring_H"] - r["amine_effect_ring_F"], places=9)
        c04 = self.ahmed[0]
        self.assertAlmostEqual(c04["amine_effect_ring_H"], log(41.8 * 3600 / 15.2), places=9)
        self.assertAlmostEqual(c04["amine_effect_ring_F"], log(430 / 72), places=9)
        self.assertEqual(c04["n_corners_with_pm"], 4)


class AhmedArrhenius(unittest.TestCase):
    """Digitised Arrhenius points (ESI Figs. S22-S35) must reproduce the ESI lifetimes."""

    def test_refit_reproduces_esi(self):
        import csv as _csv
        from digitize_ahmed_arrhenius import ROOT, refit
        rows = list(_csv.DictReader(open(ROOT / "data/primary/ahmed2017_arrhenius_points.csv", encoding="utf-8")))
        esi = {r["ahmed_compound"]: r for r in _csv.DictReader(open(ROOT / "data/primary/ahmed2017_esi.csv", encoding="utf-8"))}
        for cpd, tol in (("1", 0.002), ("2", 0.002), ("3", 0.002), ("9", 0.002), ("5", 0.06)):  # 5 is a raster figure
            pts = [(float(r["inv_T_1e3_per_K"]), float(r["ln_k_per_s"])) for r in rows if r["ahmed_compound"] == cpd]
            f = refit(pts)
            self.assertAlmostEqual(f["tau_25C_h"] / float(esi[cpd]["tau_esi_value"]), 1.0, delta=tol)
            if cpd != "5":  # ESI ± is close to the ±1 SE band of the mean regression line at 25 °C
                self.assertAlmostEqual(f["tau_half_range_1se_h"] / float(esi[cpd]["tau_esi_pm"]), 1.0, delta=0.1)
        t3 = sorted(round(1 / float(r["inv_T_1e3_per_K"]) * 1e3 - 273.15) for r in rows if r["ahmed_compound"] == "3")
        self.assertEqual(t3, [60, 65, 70])


if __name__ == "__main__":
    unittest.main()
