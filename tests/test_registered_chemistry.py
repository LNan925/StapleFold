"""Regression checks for actual NLE/HRG/cap definitions and rejection of drift."""
import copy
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from staplefold.config import load_config, normalize_config
from staplefold.backends.graph_template import parent_sequence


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

    def test_esmfold_parent_proxy_does_not_change_af3_chemistry(self):
        original = copy.deepcopy(self.config)
        c = copy.deepcopy(original)
        c["template"]["esmfold_parent_map"] = {"HRG": "A"}
        c = normalize_config(c, ROOT)
        self.assertEqual(c["chemistry"], original["chemistry"])
        self.assertEqual(c["af3"], original["af3"])
        self.assertEqual(c["peptide"], original["peptide"])
        self.assertEqual(c["template"]["esmfold_parent_map"], {"HRG": "A"})

    def test_parent_sequence_uses_proxy_and_omits_caps_without_graph_mutation(self):
        spec = copy.deepcopy(self.config["chemistry"])
        original = copy.deepcopy(spec)
        self.assertEqual(parent_sequence(spec), "KETAAALFERQHMDS")
        self.assertEqual(parent_sequence(spec, {"HRG": "A"}), "KETAAALFEAQHMDS")
        self.assertEqual(parent_sequence(spec, {"NLE": "A", "HRG": "G"}), "KETAAAAFEGQHMDS")
        self.assertEqual(spec, original)

    def test_parent_sequence_rejects_missing_parent_letter(self):
        spec = copy.deepcopy(self.config["chemistry"])
        del spec["one_letter_codes"]["HRG"]
        with self.assertRaisesRegex(ValueError, "Missing initializer parent letter"):
            parent_sequence(spec)
        self.assertEqual(parent_sequence(spec, {"HRG": "A"}), "KETAAALFEAQHMDS")

    def test_esmfold_parent_proxy_requires_applicable_initializer(self):
        settings = ({"initialization": "sequence"},
                    {"source": "existing", "pdb": "unused.pdb", "provenance": "configuration rejection test"})
        for change in settings:
            with self.subTest(change=change):
                c = copy.deepcopy(self.config)
                c["template"].update(change, esmfold_parent_map={"HRG": "A"})
                with self.assertRaisesRegex(ValueError, "esmfold_parent_map"):
                    normalize_config(c, ROOT)

    def test_esmfold_parent_proxy_rejects_unused_or_invalid_keys_and_letters(self):
        for invalid in ({"HRGG": "A"}, {"ACE": "A"}, {"NH2CAP": "A"},
                        {"HRG": "X"}, {"HRG": "AA"}, {"HRG": "a"},
                        {"HRG": None}, {1: "A"}, [], None):
            with self.subTest(invalid=invalid):
                c = copy.deepcopy(self.config)
                c["template"]["esmfold_parent_map"] = invalid
                with self.assertRaisesRegex(ValueError, "esmfold_parent_map"):
                    normalize_config(c, ROOT)

    def test_graph_timestep_accepts_finite_positive_values_up_to_two_fs(self):
        self.assertEqual(self.config["template"]["timestep_fs"], 2.0)
        for timestep in (0.25, 1, 2.0):
            with self.subTest(timestep=timestep):
                c = copy.deepcopy(self.config)
                c["template"]["timestep_fs"] = timestep
                self.assertEqual(normalize_config(c, ROOT)["template"]["timestep_fs"], timestep)
        for timestep in (0, -1, 2.01, 10**400, float("nan"), float("inf"),
                         -float("inf"), True, False, "1", None):
            with self.subTest(timestep=timestep):
                c = copy.deepcopy(self.config)
                c["template"]["timestep_fs"] = timestep
                with self.assertRaisesRegex(ValueError, "timestep_fs"):
                    normalize_config(c, ROOT)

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
