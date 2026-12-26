"""Sanity checks against the known simulation inputs."""
import json
import unittest
from pathlib import Path
import portfolio

class PortfolioTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        portfolio.main()
        cls.s=json.loads((Path(__file__).parent/"results"/"summary.json").read_text())
    def test_hplc_inverse_prediction(self):
        h=self.s["hplc"]
        self.assertGreater(h["r_squared"],.99)
        self.assertLess(abs(h["unknown_mg_L"]-8.2),.3)
        self.assertLess(h["approx_95_percent_interval_mg_L"][0],h["unknown_mg_L"])
        self.assertGreater(h["approx_95_percent_interval_mg_L"][1],h["unknown_mg_L"])
    def test_uvvis_mixture(self):
        u=self.s["uvvis"]
        self.assertLess(abs(u["estimated_A_uM"]-18),.5)
        self.assertLess(abs(u["estimated_B_uM"]-12),.5)
        self.assertLess(u["absorbance_rmse"],.01)
    def test_coatings_factorial(self):
        c=self.s["coatings"]
        self.assertEqual(c["unique_conditions"],8)
        self.assertEqual(c["runs"],24)
        self.assertLess(c["dry_time_effect_minutes"]["C drying condition"],0)
        self.assertGreater(c["adhesion_effect_score"]["A binder"],0)

if __name__=="__main__":
    unittest.main()
