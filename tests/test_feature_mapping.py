"""Reference/AF3 atom reconciliation without importing the AF3 runtime."""
import copy
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from staplefold.backends.features import make_payload, reconcile_reference_atoms


def fixture():
    atoms = []
    for residue in range(1, 4):
        for name, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("CB", "C")):
            atoms.append({"resi": residue, "name": name, "element": element, "xyz": [float(len(atoms)), 0., 0.]})
    atoms.extend([{"resi": 3, "name": "OXT", "element": "O", "xyz": [15., 0., 0.]},
                  {"resi": 1, "name": "H", "element": "H", "xyz": [0., 1., 0.]},
                  {"resi": 2, "name": "D", "element": "D", "xyz": [0., 2., 0.]}])
    reference = {"guidance_chain": "PEP", "atoms": atoms,
                 "case": {"id": "mapping_test", "endpoints": [{"position": 1, "atom": "CB"}, {"position": 2, "atom": "CB"}]}}
    lookup = {("PEP", a["resi"], a["name"]): (i, 0) for i, a in enumerate(atoms) if a["element"] not in ("H", "D")}
    lookup[("RECEPTOR", 1, "CA")] = (16, 0)
    return lookup, reference


class FeatureMapping(unittest.TestCase):
    def test_omitted_terminal_oxt_is_recorded_and_payload_still_maps(self):
        lookup, reference = fixture()
        del lookup[("PEP", 3, "OXT")]
        reconciled, missing = reconcile_reference_atoms(lookup, reference, 3)
        self.assertEqual(missing, [("PEP", 3, "OXT")])
        self.assertFalse(any(a["name"] == "OXT" for a in reconciled["atoms"]))
        payload = make_payload(lookup, reconciled, 32, {"root_repeat": 6, "middle_repeat": 1, "endpoint_weight": 2.})
        self.assertEqual(payload["target_rows"].tolist(), [4, 9])
        self.assertEqual(payload["target_weights"].tolist(), [2., 2.])

    def test_fully_mapped_reference_keeps_all_payload_arrays(self):
        lookup, reference = fixture()
        reconciled, missing = reconcile_reference_atoms(lookup, reference, 3)
        self.assertEqual(missing, [])
        options = {"root_repeat": 6, "middle_repeat": 1, "endpoint_weight": 2.}
        expected = make_payload(lookup, reference, 32, options)
        actual = make_payload(lookup, reconciled, 32, options)
        self.assertEqual(set(actual), set(expected))
        for key in expected:
            np.testing.assert_array_equal(actual[key], expected[key], err_msg=key)

    def test_missing_nonterminal_oxt_or_other_heavy_atom_fails(self):
        for key in (("PEP", 1, "OXT"), ("PEP", 3, "O"), ("PEP", 3, "CA"), ("PEP", 2, "CB")):
            with self.subTest(key=key):
                lookup, reference = fixture()
                if key[2] == "OXT":
                    reference["atoms"].append({"resi": 1, "name": "OXT", "element": "O", "xyz": [0., 0., 0.]})
                else:
                    del lookup[key]
                with self.assertRaisesRegex(ValueError, "Unmapped reference atoms"):
                    reconcile_reference_atoms(lookup, reference, 3)

    def test_unexpected_peptide_atom_fails(self):
        lookup, reference = fixture()
        lookup[("PEP", 2, "UNEXPECTED")] = (17, 0)
        with self.assertRaisesRegex(ValueError, "Unexpected peptide feature atoms"):
            reconcile_reference_atoms(lookup, reference, 3)

    def test_complete_reference_and_nested_provenance_are_preserved(self):
        lookup, reference = fixture()
        original = copy.deepcopy(reference)
        del lookup[("PEP", 3, "OXT")]
        reconciled, _ = reconcile_reference_atoms(lookup, reference, 3)
        self.assertEqual(reference, original)
        self.assertFalse(any(a["element"] in ("H", "D") for a in reconciled["atoms"]))
        reconciled["atoms"][0]["xyz"][0] = -99.
        reconciled["case"]["id"] = "changed"
        self.assertEqual(reference, original)


if __name__ == "__main__":
    unittest.main()
