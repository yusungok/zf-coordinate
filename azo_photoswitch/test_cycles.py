import csv
import tempfile
import unittest
from pathlib import Path
from enumerate_cycles import cycles
from run_pilot import ROOT


class PanelTests(unittest.TestCase):
    def test_condition_matching_and_additivity(self):
        header = (ROOT/"data/panel_template.csv").read_text().strip().split(",")
        # Synthetic numbers test the algorithm only.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"input.csv"
            for ab_temp, expected in [(20, 1), (40, 0)]:
                with path.open("w", newline="") as f:
                    writer = csv.writer(f)
                    writer.writerow(header)
                    for i,(a,b,t) in enumerate([("H","H",1),("Me","H",2),("H","F",3),("Me","F",6)]):
                        writer.writerow(["sim","core1","ACN",ab_temp if i==3 else 20,
                                         "E-pipi","ZtoE",a,b,i,350,t])
                rows = cycles(path)
                self.assertEqual(len(rows), expected)
                if rows:
                    self.assertAlmostEqual(rows[0]["interaction_ln_k"], 0)
