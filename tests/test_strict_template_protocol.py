"""Behavioral regression checks for the fixed, chemically explicit protocol.

These tests use the five audited portable bundles for input contracts. They
do not simulate ESMFold, LEaP, MD, or claim new physical validation.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from staplefold.config import load_config, normalize_config
from staplefold.chemistry import graph_hash
from staplefold.io import read_json, sha256
from staplefold.pipeline import Pipeline
from staplefold.template_protocol import (
    load_strict_manifest, validate_manifest_semantics, verify_upstream_source,
)
from staplefold.backends.strict_template import (
    expected_esmfold_sequence, terminal_amide_position, select_representative,
)
from staplefold.backends.strict_stereo import should_rebuild

CASES = ROOT / "cases/strict_protocol"
IDS = ("2LDA_cis_Z", "2MYL_cis_Z", "9FL8", "9GF9", "9GFC")


def config(cid="9GF9"):
    return load_config(CASES / cid / "case.json")


def manifest(cid="9GF9"):
    return read_json(CASES / cid / "parameters/strict_manifest.json")


class FixedProtocol(unittest.TestCase):
    def test_minimal_request_selects_the_same_fixed_method_for_all_five(self):
        for cid in IDS:
            with self.subTest(case=cid):
                c = config(cid)
                t = c["template"]
                self.assertEqual(t["backend"], "stapep_notebook")
                self.assertEqual(t["protocol"], "stapep_ff14sb_esmfold_1ns_v1")
                self.assertEqual((t["initialization"], t["esm_device"]), ("esmfold", "cpu"))
                self.assertEqual((t["steps"], t["timestep_fs"], t["report_interval"]), (500000, 2.0, 100))
                self.assertEqual((t["platform"], t["random_seed"], t["esmfold_parent_map"]), ("CUDA", 0, {}))

    def test_explicit_method_drift_is_rejected_instead_of_silently_overwritten(self):
        changes = [
            ("backend", "legacy"), ("backend", "molecular_graph"),
            ("initialization", "sequence"), ("initialization", "rdkit"),
            ("esm_device", "cuda"), ("platform", "CPU"), ("platform", "Reference"),
            ("steps", 100000), ("timestep_fs", 1.0), ("report_interval", 500),
            ("random_seed", 17), ("random_seed", False),
            ("esmfold_parent_map", {"HRG": "R"}),
            ("esmfold_parent_map", {"HRG": "A"}),
        ]
        for key, value in changes:
            with self.subTest(key=key, value=value):
                c = config()
                c["template"][key] = value
                with self.assertRaises(ValueError):
                    normalize_config(c, ROOT)

    def test_old_generation_configs_fail_with_a_migration_error(self):
        for path in (ROOT / "examples/h4.json", ROOT / "cases/9GF9/case.json"):
            with self.subTest(path=path), self.assertRaisesRegex(ValueError, "complete chemistry graph|legacy"):
                load_config(path)

    def test_fixed_timestep_rejects_nonfinite_boolean_or_changed_values(self):
        for value in (0, -1, 1, 2.01, float("nan"), float("inf"), -float("inf"), True, False, "2", None):
            with self.subTest(value=value):
                c = config()
                c["template"]["timestep_fs"] = value
                with self.assertRaisesRegex(ValueError, "template.timestep_fs"):
                    normalize_config(c, ROOT)
        for value in (2, 2.0):
            with self.subTest(value=value):
                c = config()
                c["template"]["timestep_fs"] = value
                self.assertEqual(normalize_config(c, ROOT)["template"]["timestep_fs"], 2.0)

    def test_guidance_switch_does_not_change_template_protocol_or_chemistry(self):
        full = config()
        off = copy.deepcopy(full)
        off["guidance"]["enabled"] = False
        off = normalize_config(off, ROOT)
        for key in ("template", "chemistry", "peptide", "af3"):
            self.assertEqual(off[key], full[key])
        self.assertFalse(off["guidance"]["enabled"])

    def test_explicit_existing_import_still_needs_no_esmfold_or_forcefield_runtime(self):
        c = load_config(ROOT / "examples/existing_template_demo.json")
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "import"
            Pipeline(c, {}, out).run("prepare")
            imported = read_json(out / "template/attempt_001/result.json")
            self.assertEqual(imported["status"], "STAPLEFOLD_EXISTING_TEMPLATE_IMPORTED")
            self.assertFalse(imported["new_stapep_generation"])


class ParameterAndChemistryContract(unittest.TestCase):
    def test_five_real_bundles_remain_valid_after_directory_relocation(self):
        for cid in IDS:
            with self.subTest(case=cid), tempfile.TemporaryDirectory() as temp:
                target = Path(temp) / "moved parameter bundle"
                shutil.copytree(CASES / cid / "parameters", target)
                m = load_strict_manifest(config(cid), target)
                paths = [p for pair in m["additional_residues"].values() for p in pair]
                paths += [row["Frcmod"] for row in m["covalent_info"]]
                self.assertTrue(paths)
                self.assertTrue(all(Path(p).is_file() and Path(p).is_relative_to(target) for p in paths))

    def test_changed_parameter_bytes_are_rejected_before_a_worker_can_start(self):
        with tempfile.TemporaryDirectory() as temp:
            target = Path(temp) / "bundle"
            shutil.copytree(CASES / "9GF9/parameters", target)
            m = read_json(target / "strict_manifest.json")
            asset = target / next(iter(m["files"]))
            asset.write_bytes(asset.read_bytes() + b"\nchanged\n")
            with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
                load_strict_manifest(config(), target)

    def test_another_peptides_parameter_bundle_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "chemical_graph_sha256"):
            load_strict_manifest(config("9GFC"), CASES / "9GF9/parameters")

    def test_whole_peptide_gaff_cannot_be_relabeled_as_the_current_protocol(self):
        for key, value in (("forcefield", "GAFF2"), ("parameterization", "whole_peptide")):
            with self.subTest(field=key):
                m = manifest()
                m[key] = value
                with self.assertRaisesRegex(ValueError, "ff14SB|whole-peptide"):
                    validate_manifest_semantics(config(), m)

    def test_upstream_changes_cannot_be_authorized_by_resigning_only_a_manifest(self):
        m = manifest()
        with tempfile.TemporaryDirectory() as temp:
            package = Path(temp)
            original = ROOT / "upstream/stapep-notebook-20261201/stapep"
            for name in m["upstream_files"]:
                target = package / name
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(original / name, target)
            verify_upstream_source(package, m)
            changed = package / "molecular_dynamics.py"
            changed.write_bytes(changed.read_bytes() + b"\n# different implementation\n")
            with self.assertRaisesRegex(ValueError, "does not match"):
                verify_upstream_source(package, m)
            m["upstream_files"]["molecular_dynamics.py"] = sha256(changed)
            with self.assertRaisesRegex(ValueError, "pinned upstream"):
                verify_upstream_source(package, m)

    def test_declared_ez_cannot_drift_even_when_the_atom_graph_hash_is_unchanged(self):
        c = config("2LDA_cis_Z")
        before = graph_hash(c["chemistry"])
        c["chemistry"]["staple"]["stereo"] = "E"
        self.assertEqual(graph_hash(c["chemistry"]), before)
        with self.assertRaisesRegex(ValueError, "E/Z|stereo"):
            validate_manifest_semantics(c, manifest("2LDA_cis_Z"))

    def test_nh2_cannot_silently_become_nme_or_disappear(self):
        for change in ("NME", "omit"):
            with self.subTest(change=change):
                m = manifest()
                if change == "NME":
                    m["amber_residue_names"][-1] = "NME"
                else:
                    m["sequence"] = m["sequence"].removesuffix("-NH2")
                with self.assertRaises(ValueError):
                    validate_manifest_semantics(config(), m)


class ConstructionBehavior(unittest.TestCase):
    def test_all_nonstandard_tokens_use_alanine_and_caps_are_only_removed_from_esm_input(self):
        expected = {
            "2LDA_cis_Z": "HKALHQALQDS",
            "2MYL_cis_Z": "NSGLSFEALYRAAYTMVLHK",
            "9FL8": None,
            "9GF9": "KETAAAAFEAQHMDS",
            "9GFC": "TSFAEYWALLSP",
        }
        for cid in IDS:
            with self.subTest(case=cid):
                m = manifest(cid)
                before = copy.deepcopy(m)
                sequence = expected_esmfold_sequence(m)
                tokens = m["sequence"].split("-")
                aa_tokens = [t for t in tokens if t not in {"Ac", "ACE", "NH2", "NME"}]
                self.assertEqual(len(sequence), len(aa_tokens))
                for i, token in enumerate(aa_tokens):
                    if token in m["additional_residues"]:
                        self.assertEqual(sequence[i], "A")
                if expected[cid] is not None:
                    self.assertEqual(sequence, expected[cid])
                self.assertEqual(m, before)
                self.assertEqual(terminal_amide_position(config(cid)["chemistry"]), len(config(cid)["chemistry"]["residues"]))

    def test_amide_detection_depends_on_chemical_graph_not_just_a_cap_label(self):
        spec = copy.deepcopy(config()["chemistry"])
        cap = spec["residues"][-1]
        cap["ccd"] = "UNFAMILIAR_CAP_NAME"
        self.assertEqual(terminal_amide_position(spec), cap["position"])
        nitrogen = cap["atoms"][0]
        spec["atoms"][nitrogen]["element"] = "O"
        self.assertIsNone(terminal_amide_position(spec))
        spec = copy.deepcopy(config()["chemistry"])
        nitrogen = spec["residues"][-1]["atoms"][0]
        spec["bonds"] = [b for b in spec["bonds"] if nitrogen not in b["atoms"]]
        self.assertIsNone(terminal_amide_position(spec))

    def test_stereo_rebuild_is_limited_to_a_pure_declared_ez_failure(self):
        spec = config("2LDA_cis_Z")["chemistry"]
        for stereo in ("E", "Z"):
            s = copy.deepcopy(spec)
            s["staple"]["stereo"] = stereo
            self.assertTrue(should_rebuild(s, {"status": "FAIL", "errors": ["STAPLE_EZ_DIFFERS"]}))
        for report in (
            {"status": "PASS", "errors": []},
            {"status": "FAIL", "errors": ["STAPLE_EZ_DIFFERS", "CIP_DIFFERS"]},
            {"status": "FAIL", "errors": ["MISSING_HEAVY_ATOM"]},
        ):
            self.assertFalse(should_rebuild(spec, report))
        for missing in ({}, {"order": 1, "stereo": None}, {"order": 2, "stereo": None}):
            self.assertFalse(should_rebuild({"staple": missing}, {"status": "FAIL", "errors": ["STAPLE_EZ_DIFFERS"]}))


class RepresentativeFrameBehavior(unittest.TestCase):
    """A mutating RMSD fake models the important documented pytraj side effect."""
    def fixture(self, helper_calls=1, fail=False):
        import numpy as np
        from types import SimpleNamespace

        class Trajectory:
            def __init__(self):
                self.xyz = np.arange(12, dtype=float).reshape(2, 2, 3)
                self.n_frames = 2

            def __getitem__(self, index):
                return SimpleNamespace(to_ndarray=lambda: self.xyz[index])

        trajectory = Trajectory()
        events = {"rmsd": 0, "helper": 0}

        def rmsd(traj):
            events["rmsd"] += 1
            traj.xyz += 10.0  # In-place alignment must not be repeated.
            return np.array([2.0, 0.25])

        pytraj = SimpleNamespace(rmsd=rmsd)

        def save_mean_structure(path):
            events["helper"] += 1
            if fail:
                raise RuntimeError("helper failure")
            for _ in range(helper_calls):
                pytraj.rmsd(trajectory)

        pcp = SimpleNamespace(trajectory=trajectory, _save_mean_structure=save_mean_structure)
        return pcp, pytraj, rmsd, events

    def test_the_actual_helpers_single_selected_frame_is_used_without_realignment(self):
        import numpy as np
        pcp, pytraj, original, events = self.fixture()
        before = pcp.trajectory.xyz.copy()
        index, xyz, rmsd = select_representative(pcp, pytraj, "unused.pdb")
        self.assertEqual(events, {"rmsd": 1, "helper": 1})
        self.assertEqual(index, 1)
        np.testing.assert_array_equal(xyz, before[1] + 10.0)
        self.assertIs(pytraj.rmsd, original)
        pcp.trajectory.xyz[:] = 999.0
        np.testing.assert_array_equal(xyz, before[1] + 10.0)

    def test_a_changed_helper_calling_rmsd_twice_is_rejected(self):
        pcp, pytraj, original, _ = self.fixture(helper_calls=2)
        with self.assertRaisesRegex(ValueError, "call count"):
            select_representative(pcp, pytraj, "unused.pdb")
        self.assertIs(pytraj.rmsd, original)

    def test_rmsd_is_restored_even_if_upstream_export_fails(self):
        pcp, pytraj, original, _ = self.fixture(fail=True)
        with self.assertRaisesRegex(RuntimeError, "helper failure"):
            select_representative(pcp, pytraj, "unused.pdb")
        self.assertIs(pytraj.rmsd, original)


if __name__ == "__main__":
    unittest.main()
