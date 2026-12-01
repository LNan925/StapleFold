"""Input regressions: invalid E/Z references must fail before heavy execution."""
import copy
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from staplefold.config import load_config, normalize_config
from staplefold.chemistry import graph_hash
from staplefold.io import read_json
from staplefold.template_protocol import validate_manifest_semantics
from staplefold.stereo_contract import (
    DOUBLE_REFERENCE, validate_staple_reference, stereo_reference_sha256,
    validate_stereo_manifest,
)


def alkene(stereo="Z"):
    """A small neutral CH3-CH=CH-CH3 graph; no physical calculation is implied."""
    atoms = [{"index": i, "residue": 1 if i < 2 else 2,
              "name": "CE" if i in (1, 2) else "CB", "element": "C",
              "formal_charge": 0} for i in range(4)]
    return {"schema_version": 1, "atoms": atoms,
            "residues": [{"position": 1, "ccd": "SYN"}, {"position": 2, "ccd": "SYN"}],
            "net_charge": 0,
            "bonds": [{"atoms": [0, 1], "order": 1, "kind": "internal"},
                      {"atoms": [1, 2], "order": 2, "kind": "staple"},
                      {"atoms": [2, 3], "order": 1, "kind": "internal"}],
            "staple": {"positions": [1, 2], "atoms": ["CE", "CE"],
                       "order": 2, "stereo": stereo, "stereo_neighbors": [0, 3]}}


def schema2(spec):
    return {"schema_version": 2, "chemical_graph_sha256": graph_hash(spec),
            "stereo_reference_sha256": stereo_reference_sha256(spec)}


class StereoInputContract(unittest.TestCase):
    def test_repeated_endpoints_are_rejected_during_normalization(self):
        config = load_config(ROOT / "cases/strict_protocol/2LDA_cis_Z/case.json")
        config["chemistry"]["staple"]["stereo_neighbors"] = [28, 64]
        with self.assertRaises(ValueError):
            normalize_config(config, ROOT)

    def test_invalid_neighbor_types_range_and_order_are_rejected(self):
        original = load_config(ROOT / "cases/strict_protocol/2LDA_cis_Z/case.json")
        for neighbors in ([True, 63], [27.0, 63], [27, 99999], [-1, 63], [63, 27],
                          None, [], [27], [27, 63, 64], "27,63"):
            with self.subTest(neighbors=neighbors):
                config = copy.deepcopy(original)
                config["chemistry"]["staple"]["stereo_neighbors"] = neighbors
                with self.assertRaises(ValueError):
                    normalize_config(config, ROOT)

    def test_metadata_must_identify_the_actual_double_staple_bond(self):
        for change in ("endpoint", "metadata_order", "actual_order", "no_staple"):
            with self.subTest(change=change):
                spec = alkene()
                if change == "endpoint":
                    spec["staple"]["atoms"][0] = "CB"
                elif change == "metadata_order":
                    spec["staple"]["order"] = 1
                elif change == "actual_order":
                    spec["bonds"][1]["order"] = 1
                else:
                    spec["bonds"][1]["kind"] = "internal"
                with self.assertRaises(ValueError):
                    validate_staple_reference(spec)

    def test_charge_noncarbon_or_extra_bond_order_is_not_guessed_as_EZ(self):
        for change in ("charge", "noncarbon", "substituent_double_bond", "hydrogen_reference", "unknown_element"):
            with self.subTest(change=change):
                spec = alkene()
                if change == "charge":
                    spec["atoms"][1]["formal_charge"] = 1
                elif change == "noncarbon":
                    spec["atoms"][1]["element"] = "N"
                elif change == "substituent_double_bond":
                    spec["bonds"][0]["order"] = 2
                else:
                    spec["atoms"][0]["element"] = "H" if change == "hydrogen_reference" else "X"
                with self.assertRaisesRegex(ValueError, "Unsupported E/Z chemistry"):
                    stereo_reference_sha256(spec)

    def test_alternative_real_adjacent_substituent_cannot_redefine_EZ(self):
        spec = alkene()
        spec["atoms"].append({"index": 4, "residue": 1, "name": "OTHER",
                              "element": "C", "formal_charge": 0})
        spec["bonds"].append({"atoms": [1, 4], "order": 1, "kind": "internal"})
        # Both alternatives are distinct and truly bonded to the endpoint.
        # This is now a multiply substituted alkene, so even re-hashing must
        # fail rather than assuming which reference is CIP-high priority.
        for neighbors in ([0, 3], [4, 3]):
            with self.subTest(neighbors=neighbors):
                spec["staple"]["stereo_neighbors"] = neighbors
                with self.assertRaisesRegex(ValueError, "general CIP assignment is not supported"):
                    stereo_reference_sha256(spec)

    def test_valid_reversed_endpoint_order_cannot_reuse_another_binding(self):
        spec = alkene()
        manifest = schema2(spec)
        reversed_spec = copy.deepcopy(spec)
        reversed_spec["staple"]["positions"].reverse()
        reversed_spec["staple"]["stereo_neighbors"].reverse()
        validate_staple_reference(reversed_spec)  # A chemically valid ordered reference.
        self.assertEqual(graph_hash(spec), graph_hash(reversed_spec))
        with self.assertRaisesRegex(ValueError, "does not bind"):
            validate_stereo_manifest(reversed_spec, manifest)

    def test_legal_E_and_Z_bind_separately_without_changing_graph_hash(self):
        e, z = alkene("E"), alkene("Z")
        self.assertEqual(graph_hash(e), graph_hash(z))
        self.assertNotEqual(stereo_reference_sha256(e), stereo_reference_sha256(z))
        for spec in (e, z):
            before = copy.deepcopy(spec)
            manifest = schema2(spec)
            original_manifest = copy.deepcopy(manifest)
            result = validate_stereo_manifest(spec, manifest)
            self.assertEqual(result["reference"]["expected_EZ"], spec["staple"]["stereo"])
            self.assertEqual(result["reference"]["reference_definition"], DOUBLE_REFERENCE)
            self.assertEqual(spec, before)
            self.assertEqual(manifest, original_manifest)
        with self.assertRaisesRegex(ValueError, "does not bind"):
            validate_stereo_manifest(z, schema2(e))

    def test_requested_crosslink_EZ_is_part_of_validation(self):
        spec = alkene("Z")
        requested = {"positions": [1, 2], "atoms": ["CE", "CE"],
                     "bond_order": 2, "stereo": "E"}
        with self.assertRaisesRegex(ValueError, "requested E/Z crosslink differ"):
            validate_stereo_manifest(spec, schema2(spec), requested)

    def test_schema2_missing_or_malformed_binding_is_rejected(self):
        spec = alkene()
        for value in (None, "", "0" * 64, 1, True, []):
            with self.subTest(value=value):
                manifest = {"schema_version": 2, "chemical_graph_sha256": graph_hash(spec),
                            "stereo_reference_sha256": value}
                with self.assertRaisesRegex(ValueError, "Schema-2 stereo_reference_sha256"):
                    validate_stereo_manifest(spec, manifest)

    def test_unreviewed_schema1_requires_explicit_migration(self):
        spec = alkene()
        spec["id"] = "2LDA_cis_Z"  # Case names are not migration authorization.
        manifest = {"schema_version": 1, "chemical_graph_sha256": graph_hash(spec)}
        with self.assertRaisesRegex(ValueError, "five fixed audited bindings"):
            validate_stereo_manifest(spec, manifest)
        manifest.update(schema_version=2, stereo_reference_sha256=stereo_reference_sha256(spec))
        validate_stereo_manifest(spec, manifest)

    def test_five_archived_schema1_bundles_keep_their_original_identity(self):
        for cid in ("2LDA_cis_Z", "2MYL_cis_Z", "9FL8", "9GF9", "9GFC"):
            with self.subTest(case=cid):
                folder = ROOT / "cases/strict_protocol" / cid
                config = load_config(folder / "case.json")
                manifest = read_json(folder / "parameters/strict_manifest.json")
                before = copy.deepcopy((config, manifest))
                result = validate_stereo_manifest(config["chemistry"], manifest, config["peptide"]["crosslink"])
                self.assertEqual(result["schema_version"], 1)
                self.assertEqual(graph_hash(config["chemistry"]), manifest["chemical_graph_sha256"])
                self.assertEqual((config, manifest), before)
                self.assertNotIn("stereo_reference_sha256", manifest)

    def test_schema1_valid_EZ_change_still_requires_a_new_binding(self):
        folder = ROOT / "cases/strict_protocol/2LDA_cis_Z"
        config = load_config(folder / "case.json")
        manifest = read_json(folder / "parameters/strict_manifest.json")
        config["chemistry"]["staple"]["stereo"] = "E"
        config["peptide"]["crosslink"]["stereo"] = "E"
        manifest["crosslink"]["stereo"] = "E"
        self.assertEqual(graph_hash(config["chemistry"]), manifest["chemical_graph_sha256"])
        with self.assertRaisesRegex(ValueError, "five fixed audited bindings"):
            validate_stereo_manifest(config["chemistry"], manifest, config["peptide"]["crosslink"])
        manifest.update(schema_version=2,
                        stereo_reference_sha256=stereo_reference_sha256(config["chemistry"], config["peptide"]["crosslink"]))
        validate_stereo_manifest(config["chemistry"], manifest, config["peptide"]["crosslink"])

    def test_single_bond_cannot_smuggle_an_EZ_reference(self):
        folder = ROOT / "cases/strict_protocol/9GF9"
        config = load_config(folder / "case.json")
        for change in ({"stereo": "Z"}, {"stereo_neighbors": [0, 1]}):
            with self.subTest(change=change):
                spec = copy.deepcopy(config["chemistry"])
                spec["staple"].update(change)
                with self.assertRaisesRegex(ValueError, "Single staple bond"):
                    validate_staple_reference(spec)

    def test_full_manifest_requires_schema2_for_a_new_legal_EZ_binding(self):
        folder = ROOT / "cases/strict_protocol/2LDA_cis_Z"
        for stereo in ("E", "Z"):
            with self.subTest(stereo=stereo):
                config = load_config(folder / "case.json")
                manifest = read_json(folder / "parameters/strict_manifest.json")
                config["chemistry"]["staple"]["stereo"] = stereo
                config["peptide"]["crosslink"]["stereo"] = stereo
                manifest["crosslink"]["stereo"] = stereo
                if stereo == "E":
                    with self.assertRaisesRegex(ValueError, "five fixed audited bindings"):
                        validate_manifest_semantics(config, manifest)
                manifest.update(schema_version=2,
                                stereo_reference_sha256=stereo_reference_sha256(config["chemistry"], config["peptide"]["crosslink"]))
                validate_manifest_semantics(config, manifest)


if __name__ == "__main__":
    unittest.main()
