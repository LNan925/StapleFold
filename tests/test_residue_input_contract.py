"""Lightweight regression checks for registered residue identity boundaries."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from staplefold.config import load_config
from staplefold.template_protocol import validate_manifest_semantics
from staplefold.residue_contract import (
    canonical_amber_identity, standard_residue_positions,
    validate_residue_contract, standard_ff14sb_candidates,
)


def case_and_manifest(case="9GF9"):
    directory = ROOT / "cases" / "strict_protocol" / case
    return load_config(directory / "case.json"), json.loads(
        (directory / "parameters" / "strict_manifest.json").read_text(encoding="utf-8")
    )


def synthetic(ccds, native):
    spec = {"residues": [dict(position=i + 1, ccd=ccd) for i, ccd in enumerate(ccds)]}
    return spec, dict(additional_residues={}, residue_aliases={}, amber_residue_names=native)


class ManifestAliasRegression(unittest.TestCase):
    def test_standard_ala_cannot_be_added_to_custom_parameter_namespace(self):
        config, manifest = case_and_manifest()
        manifest["additional_residues"]["ALA"] = copy.deepcopy(
            next(iter(manifest["additional_residues"].values()))
        )
        with self.assertRaisesRegex(ValueError, "reserved|standard|Standard"):
            validate_manifest_semantics(config, manifest)


class ResidueNamespace(unittest.TestCase):
    def test_all_five_audited_bundles_keep_native_standard_and_cap_positions(self):
        for case in ("2LDA_cis_Z", "2MYL_cis_Z", "9FL8", "9GF9", "9GFC"):
            with self.subTest(case=case):
                config, manifest = case_and_manifest(case)
                before = copy.deepcopy((config, manifest))
                expected = validate_residue_contract(config["chemistry"], manifest)
                candidates = standard_ff14sb_candidates(
                    config["chemistry"], manifest, manifest["amber_residue_names"]
                )
                self.assertEqual(set(expected), standard_residue_positions(config["chemistry"]))
                self.assertEqual(set(candidates), set(expected))
                self.assertEqual(expected[0], "ACE")
                self.assertEqual(expected[len(manifest["amber_residue_names"]) - 1], "NHE")
                self.assertEqual((config, manifest), before)
        config, manifest = case_and_manifest()
        expected = validate_residue_contract(config["chemistry"], manifest)
        self.assertEqual([expected[i] for i in (4, 5, 6)], ["ALA", "ALA", "ALA"])
        self.assertEqual(expected[12], "HIE")
        self.assertNotIn(7, expected)  # NLE remains nonstandard.
        self.assertNotIn(10, expected)  # HRG remains nonstandard.

    def test_additional_parameters_cannot_override_standard_variants_or_caps(self):
        protected = (
            "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL "
            "HID HIE HIP CYX CYM ASH GLH LYN ACE NHE NME NH2 NH2CAP NALA CALA NHID CHIE NCYX CLYN A"
        ).split()
        for alias in protected:
            with self.subTest(alias=alias):
                spec, manifest = synthetic(["ALA"], ["ALA"])
                manifest["additional_residues"][alias] = ["custom.prepin", "custom.frcmod"]
                with self.assertRaisesRegex(ValueError, "reserved"):
                    validate_residue_contract(spec, manifest)

    def test_reserved_aliases_cannot_be_redirected_to_custom_or_other_standard_names(self):
        for source, target in (("ALA", "HRC"), ("HIE", "HRC"), ("CYM", "HRC"),
                               ("NHE", "HRC"), ("NALA", "HRC"), ("LYS", "ALA"),
                               ("HIE", "HIP"), ("CYX", "CYM"), ("A", "HRC")):
            with self.subTest(source=source, target=target):
                spec, manifest = synthetic(["ALA"], ["ALA"])
                manifest["residue_aliases"] = {source: target}
                with self.assertRaisesRegex(ValueError, "Reserved"):
                    validate_residue_contract(spec, manifest)

    def test_custom_aliases_cannot_impersonate_standard_names_even_through_a_chain(self):
        for target in ("ALA", "HIS", "HID", "CYX", "CYM", "ASH", "GLH", "LYN", "ACE", "NHE", "NALA", "A"):
            with self.subTest(target=target):
                spec, manifest = synthetic(["ALA"], ["ALA"])
                manifest["residue_aliases"] = {"AAC": "BBC", "BBC": target}
                with self.assertRaisesRegex(ValueError, "impersonate"):
                    validate_residue_contract(spec, manifest)

    def test_standard_graph_identity_cannot_use_a_custom_native_name(self):
        spec, manifest = synthetic(["ALA"], ["AAC"])
        with self.assertRaisesRegex(ValueError, "Standard/cap"):
            validate_residue_contract(spec, manifest)

    def test_custom_graph_identity_cannot_borrow_a_standard_native_name(self):
        spec, manifest = synthetic(["HRG"], ["ALA"])
        with self.assertRaisesRegex(ValueError, "reserved"):
            validate_residue_contract(spec, manifest)

    def test_protonation_and_disulfide_variants_are_standard_not_custom(self):
        variants = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS", "CYX": "CYS", "CYM": "CYS",
                    "ASH": "ASP", "GLH": "GLU", "LYN": "LYS"}
        spec, manifest = synthetic(list(variants.values()), list(variants))
        manifest["residue_aliases"] = dict(variants)
        expected = validate_residue_contract(spec, manifest)
        self.assertEqual(expected, dict(enumerate(variants)))
        for amber, family in variants.items():
            self.assertEqual(canonical_amber_identity(amber), family)
        self.assertIsNone(canonical_amber_identity("NLE"))
        self.assertIsNone(canonical_amber_identity("HRC"))

    def test_explicit_variant_graph_and_histidine_protonation_cannot_be_erased(self):
        for graph, native in (("HID", "HIE"), ("CYX", "CYS"), ("CYM", "CYS"),
                              ("ASH", "ASP"), ("GLH", "GLU"), ("LYN", "LYS"), ("HIS", "HIS")):
            with self.subTest(graph=graph, native=native):
                spec, manifest = synthetic([graph], [native])
                with self.assertRaises(ValueError):
                    validate_residue_contract(spec, manifest)

    def test_standard_positions_do_not_consult_the_additional_residue_dictionary(self):
        config, manifest = case_and_manifest()
        expected = standard_residue_positions(config["chemistry"])
        manifest["additional_residues"]["ALA"] = ["fake.prepin", "fake.frcmod"]
        self.assertTrue({4, 5, 6}.issubset(expected))
        self.assertEqual(standard_residue_positions(config["chemistry"]), expected)
        with self.assertRaisesRegex(ValueError, "reserved"):
            standard_ff14sb_candidates(config["chemistry"], manifest, manifest["amber_residue_names"])


class StandardLibrarySelection(unittest.TestCase):
    def test_uncapped_terminals_allow_atom_set_based_terminal_library_selection(self):
        spec, manifest = synthetic(["ALA", "SER"], ["ALA", "SER"])
        self.assertEqual(standard_ff14sb_candidates(spec, manifest, ["ALA", "SER"]),
                         {0: ("ALA", "NALA"), 1: ("SER", "CSER")})
        self.assertEqual(standard_ff14sb_candidates(spec, manifest, ["NALA", "CSER"]),
                         {0: ("NALA",), 1: ("CSER",)})

    def test_internal_and_opposite_terminal_names_are_rejected(self):
        spec, manifest = synthetic(["ALA", "ALA", "SER"], ["ALA", "ALA", "SER"])
        for observed in (["ALA", "NALA", "SER"], ["CALA", "ALA", "SER"], ["ALA", "ALA", "NSER"]):
            with self.subTest(observed=observed), self.assertRaisesRegex(ValueError, "Terminal"):
                standard_ff14sb_candidates(spec, manifest, observed)
        manifest["amber_residue_names"][1] = "NALA"
        with self.assertRaisesRegex(ValueError, "internal"):
            validate_residue_contract(spec, manifest)

    def test_observed_standard_residue_cannot_disappear_from_audit_by_renaming(self):
        config, manifest = case_and_manifest()
        observed = manifest["amber_residue_names"].copy()
        observed[4] = "HRC"
        with self.assertRaisesRegex(ValueError, "Standard topology"):
            standard_ff14sb_candidates(config["chemistry"], manifest, observed)

    def test_observed_histidine_and_custom_identity_must_match_declared_names(self):
        config, manifest = case_and_manifest()
        for index, new_name in ((12, "HID"), (7, "ALA"), (10, "NLC")):
            with self.subTest(index=index, name=new_name):
                observed = manifest["amber_residue_names"].copy()
                observed[index] = new_name
                with self.assertRaises(ValueError):
                    standard_ff14sb_candidates(config["chemistry"], manifest, observed)

    def test_cap_identity_cannot_be_replaced_by_another_cap(self):
        spec, manifest = synthetic(["ACE", "ALA", "NH2CAP"], ["ACE", "ALA", "NHE"])
        self.assertEqual(standard_ff14sb_candidates(spec, manifest, ["ACE", "ALA", "NHE"]),
                         {0: ("ACE",), 1: ("ALA",), 2: ("NHE",)})
        manifest["amber_residue_names"][-1] = "NME"
        with self.assertRaisesRegex(ValueError, "Standard/cap"):
            validate_residue_contract(spec, manifest)

    def test_observed_residue_count_must_match_graph(self):
        spec, manifest = synthetic(["ALA", "SER"], ["ALA", "SER"])
        with self.assertRaisesRegex(ValueError, "residue count"):
            standard_ff14sb_candidates(spec, manifest, ["ALA"])


if __name__ == "__main__":
    unittest.main()
