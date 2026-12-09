import unittest
from run_pilot import ROOT, analyze, load


class PilotTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = analyze(load(ROOT / "data/averdunk_table1.csv"))

    def test_factorial(self):
        grid = [r for r in self.rows if r["design"] == "position_x_group"]
        self.assertEqual(len(grid), 18)
        ex = next(r for r in grid if (r["base"], r["AB"]) == ("4b", "4k"))
        self.assertAlmostEqual(ex["interaction_ln_k"], -0.421978, places=5)
        self.assertAlmostEqual(ex["optical_interaction_eV"], -0.010150, places=5)

    def test_symmetric_cycle(self):
        r = next(r for r in self.rows if r["design"] == "symmetric_3_5_Me")
        self.assertAlmostEqual(r["predicted_additive_h"], 138.54599, places=4)
        self.assertEqual(r["observed_h"], 77.8)

    def test_temperature_footnotes(self):
        blocked = [r for r in self.rows if r["thermal_status"] == "mixed_temperature"]
        self.assertEqual(len(blocked), 2)
        self.assertTrue(all(r["interaction_ln_k"] == "" for r in blocked))
