from __future__ import annotations

import copy
import csv
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from staplefold.config import load_config, normalize_config
from staplefold.inputs import assemble, merge_ccd
from staplefold.io import read_json
from staplefold.pipeline import Pipeline
from staplefold.inference import environment, prediction_command


def fixture_config(chain="P", seeds=None, context=False):
    ref = read_json(ROOT / "validation/legacy_example/reference.json")
    names = ref["names"]
    from staplefold.config import BACK
    tokens = [BACK.get(n, "H" if n == "HIE" else "C" if n == "CYX" else n) for n in names]
    bonds = ref["bondedAtomPairs"]
    disulfides = [[a[1], b[1]] for a, b in bonds if a[2] == b[2] == "SG"]
    raw = {"name": "integration_demo", "peptide": {"chain_id": chain, "tokens": tokens, "crosslink": {"positions": [20, 24], "atoms": ["C9", "C2"], "bond_order": 1, "stereo": None}, "disulfides": disulfides}, "template": {"source": "existing", "pdb": str(ROOT / "validation/legacy_template.pdb"), "provenance": "Historical deployment reference; interface test only"}, "af3": {"seeds": seeds or [7, 19], "num_samples": 2}}
    if context:
        raw["af3"]["context_input"] = {"sequences": [{"protein": {"id": "R", "sequence": "GAS", "unpairedMsa": ">query\nGAS\n", "pairedMsa": "", "templates": []}}, {"ligand": {"id": "Z", "ccdCodes": ["ZN"]}}], "bondedAtomPairs": []}
    return normalize_config(raw, ROOT)


class Interfaces(unittest.TestCase):
    def test_arbitrary_chain_seeds_and_context_survive(self):
        config = fixture_config("PEP", [0, 17, 93], True)
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "prepared"
            assemble(config, config["template"]["pdb"], out)
            data, ref = read_json(out / "input.json"), read_json(out / "reference.json")
            self.assertEqual(data["modelSeeds"], [0, 17, 93])
            self.assertEqual([next(iter(x.values()))["id"] for x in data["sequences"]], ["R", "Z", "PEP"])
            self.assertEqual(ref["guidance_chain"], "PEP")
            self.assertTrue(all(a[0] == "PEP" for pair in data["bondedAtomPairs"] for a in pair))
            self.assertEqual(len(data["bondedAtomPairs"]), 4)
            self.assertEqual(data["extraCovalentAtomPairs"][0]["bondOrder"], 1)

    def test_seed_errors_and_stereo_errors_fail_early(self):
        for bad in ([1, 1], [], [True], [-1], [2**32]):
            raw = fixture_config()
            raw["af3"]["seeds"] = bad
            with self.assertRaises(ValueError):
                normalize_config(raw, ROOT)
        raw = load_config(ROOT / "cases/strict_protocol/9FL8/case.json")
        raw["peptide"]["crosslink"]["stereo"] = None
        with self.assertRaisesRegex(ValueError, "Specify E/Z"):
            normalize_config(raw, ROOT)

    def test_resume_checks_config_and_artifact_hashes(self):
        config = fixture_config()
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "run with spaces"
            first = Pipeline(config, {}, out).run("prepare")
            second = Pipeline(config, {}, out, resume=True).run("prepare")
            self.assertEqual(first["result"], second["result"])
            changed = copy.deepcopy(config)
            changed["af3"]["seeds"] = [33]
            with self.assertRaisesRegex(ValueError, "Resume refused"):
                Pipeline(changed, {}, out, resume=True).run("prepare")
            (out / "prepare/attempt_001/input.json").write_text("{}")
            with self.assertRaisesRegex(ValueError, "artifact changed"):
                Pipeline(config, {}, out, resume=True).run("prepare")

    def test_missing_or_wrong_template_fails_without_success_receipt(self):
        config = fixture_config()
        config["peptide"]["residue_names"][0] = "ALA"
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "run"
            with self.assertRaisesRegex(ValueError, "residue identities"):
                Pipeline(config, {}, out).run("prepare")
            self.assertEqual(read_json(out / "status.json")["status"], "FAILED")
            self.assertFalse((out / "prepare/receipt.json").exists())

    def test_conflicting_ccd_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            merge_ccd("data_FOO\n_chem_comp.id FOO\n", "data_FOO\n_chem_comp.id BAR\n")

    def test_guidance_ablation_preserves_other_inference_settings(self):
        full = fixture_config()["guidance"]
        self.assertIs(full["enabled"], True)
        off = dict(full, enabled=False)
        enabled = environment({}, (full, "fragment.npz"))
        disabled = environment({}, (off, "fragment.npz"))
        self.assertEqual([k for k in enabled if enabled[k] != disabled[k]], ["AF3_HF3_V9_ENABLE"])
        self.assertEqual(disabled["AF3_HF3_V9_ENABLE"], "0")
        for invalid in (0, 1, "false", None):
            config = fixture_config()
            config["guidance"]["enabled"] = invalid
            with self.assertRaisesRegex(ValueError, "guidance.enabled"):
                normalize_config(config, ROOT)

    def test_guidance_config_overrides_stale_runtime_flags(self):
        options = dict(fixture_config()["guidance"], enabled=False)
        runtime = {"environment": {"AF3_HF3_V9_ENABLE": "1"}, "af3_environment": {"AF3_HF3_V9_ENABLE": "1"}}
        with patch.dict(os.environ, {"AF3_HF3_V9_ENABLE": "1", "AF3_HF3_STALE": "1"}):
            env = environment(runtime, (options, "fragment.npz"), backend="af3")
        self.assertEqual(env["AF3_HF3_V9_ENABLE"], "0")
        self.assertNotIn("AF3_HF3_STALE", env)
        self.assertEqual(env["AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ"], str(Path("fragment.npz").resolve()))

    def test_legacy_generation_cannot_be_reenabled_with_old_settings(self):
        for settings in ({}, {"timestep_fs": 1}, {"esmfold_parent_map": {"ORA": "A"}}):
            with self.subTest(settings=settings):
                config = fixture_config()
                config["template"]["source"] = "stapep"
                config["template"].update(settings)
                with self.assertRaisesRegex(ValueError, "registered complete chemistry graph"):
                    normalize_config(config, ROOT)

    def test_legacy_temporal_policy_is_not_a_current_protocol_switch(self):
        for original in (fixture_config(), load_config(ROOT / "cases/strict_protocol/9GF9/case.json")):
            self.assertNotIn("temporal_bond_policy", original["template"])
            for value in ("strict", "thermal", None, True):
                with self.subTest(source=original["template"]["source"], value=value):
                    config = copy.deepcopy(original)
                    config["template"]["temporal_bond_policy"] = value
                    with self.assertRaisesRegex(ValueError, "Unknown template fields.*temporal_bond_policy"):
                        normalize_config(config, ROOT)

    def test_inference_uses_configurable_samples_and_recycles(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            for name in ("python", "runner.py"):
                (root / name).touch()
            runtime = {"af3_python": str(root / "python"), "af3_runner": str(root / "runner.py"), "model_dir": temp}
            command = prediction_command(runtime, fixture_config(), "input with spaces.json", "output with spaces", 768)
            self.assertIn("--num_diffusion_samples=2", command)
            self.assertIn("--buckets=768", command)
            self.assertIn("--json_path=input with spaces.json", command)
            self.assertNotIn("shell", command)


if __name__ == "__main__":
    unittest.main()
