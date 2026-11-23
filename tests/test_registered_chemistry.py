"""Regression checks for actual NLE/HRG/cap definitions and rejection of drift."""
import copy
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from staplefold.config import load_config, normalize_config


class RegisteredChemistry(unittest.TestCase):
    def setUp(self):
        self.config = load_config(ROOT / "cases/9GF9/case.json")

    def test_complete_nle_hrg_and_caps_keep_exact_identity(self):
        c = self.config
        self.assertEqual(c["peptide"]["residue_names"][7], "NLE")
        self.assertEqual(c["peptide"]["residue_names"][10], "HRG")
        self.assertEqual(c["peptide"]["residue_names"][0], "ACE")
        self.assertEqual(c["peptide"]["residue_names"][-1], "NH2CAP")
        self.assertEqual(c["template"]["backend"], "molecular_graph")
        nh1 = next(a for a in c["chemistry"]["atoms"] if a["resname"] == "HRG" and a["name"] == "NH1")
        self.assertEqual(nh1["formal_charge"], 1)
        self.assertEqual(c["af3"]["seeds"], [1, 2, 3, 4, 5, 6])

    def test_endpoint_or_bond_order_drift_is_rejected(self):
        c = copy.deepcopy(self.config)
        c["peptide"]["crosslink"].update(bond_order=2, stereo="E")
        with self.assertRaisesRegex(ValueError, "staple differs"):
            normalize_config(c, ROOT)
        c = copy.deepcopy(self.config)
        c["peptide"]["crosslink"]["atoms"][0] = "CB"
        with self.assertRaisesRegex(ValueError, "staple differs"):
            normalize_config(c, ROOT)

    def test_charge_drift_is_rejected(self):
        c = copy.deepcopy(self.config)
        atom = next(a for a in c["chemistry"]["atoms"] if a["resname"] == "HRG" and a["name"] == "NH1")
        atom["formal_charge"] = 0
        with self.assertRaisesRegex(ValueError, "formal charge mismatch"):
            normalize_config(c, ROOT)

    def test_nle_hrg_cannot_bypass_registration(self):
        c = copy.deepcopy(self.config)
        c.pop("chemistry")
        with self.assertRaisesRegex(ValueError, "no registered complete chemical graph"):
            normalize_config(c, ROOT)


if __name__ == "__main__":
    unittest.main()
