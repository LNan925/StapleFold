"""Exercise renamed launchers and output reports without model runtimes."""
from __future__ import annotations

import csv
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import tomllib
import unittest

ROOT = Path(__file__).resolve().parents[1]
UPSTREAM = ROOT / "upstream/StapleFold-v0.1.0"
sys.path.insert(0, str(ROOT / "src"))
from staplefold.backends import outputs


def load_legacy_checker():
    spec = importlib.util.spec_from_file_location(
        "staplefold_legacy_output_checker", UPSTREAM / "deployment/validate_outputs.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def find_bash():
    if os.name == "nt":
        candidates = [Path(os.environ.get("ProgramFiles", "C:/Program Files")) / "Git/bin/bash.exe"]
        return next((str(p) for p in candidates if p.is_file()), None)
    return shutil.which("bash")


class LauncherNaming(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bash = find_bash()
        if cls.bash is None:
            raise unittest.SkipTest("Bash is required to execute the Linux launchers")

    def launch(self, script, variables):
        with tempfile.TemporaryDirectory(prefix="StapleFold naming checks ") as directory:
            root = Path(directory)
            source = root / "input with spaces.json"
            source.write_text("{}", encoding="utf-8")
            guidance = root / "guidance with spaces.npz"
            guidance.write_bytes(b"stub guidance; no model features")
            models = root / "model weights"
            models.mkdir()
            capture = root / "invocation.bin"
            env_capture = root / "guidance-env.bin"
            interpreters = {}
            for label in ("new", "legacy"):
                stub = root / (label + " python")
                stub.write_text(
                    "#!/usr/bin/env bash\n"
                    + "printf '%s\\0' '" + label + "' \"$@\" > \"$STAPLEFOLD_TEST_CAPTURE\"\n"
                    + "printf '%s\\0' \"$AF3_HF3_V9_ENABLE\" \"$AF3_HF3_EXTRA_COV_ENABLE\" "
                    + "\"$AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ\" > \"$STAPLEFOLD_TEST_ENV_CAPTURE\"\n",
                    encoding="utf-8", newline="\n",
                )
                stub.chmod(0o755)
                interpreters[label] = stub.as_posix()
            env = dict(os.environ)
            for key in ("STAPLEFOLD_PYTHON", "STAPLEDFOLD_PYTHON"):
                env.pop(key, None)
            env.update({key: interpreters.get(value, value) for key, value in variables.items()})
            env.update(STAPLEFOLD_TEST_CAPTURE=capture.as_posix(),
                       STAPLEFOLD_TEST_ENV_CAPTURE=env_capture.as_posix())
            result = subprocess.run(
                [self.bash, "--noprofile", "--norc", (UPSTREAM / script).as_posix(),
                 source.as_posix(), guidance.as_posix(), (root / "new output").as_posix(),
                 models.as_posix(), "768"],
                env=env, capture_output=True, text=True, timeout=30,
            )
            arguments = capture.read_bytes().decode().split("\0")[:-1] if capture.exists() else []
            settings = env_capture.read_bytes().decode().split("\0")[:-1] if env_capture.exists() else []
            return result, arguments, settings

    def check_selection(self, variables, expected):
        for script in ("deployment/run_installed_inference.sh", "scripts/run_staplefold_inference.sh"):
            with self.subTest(script=script):
                result, arguments, settings = self.launch(script, variables)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(arguments[0], expected)
                self.assertEqual(arguments[1], "-u")
                self.assertTrue(arguments[2].endswith("/src/alphafold3/run_alphafold.py"))
                self.assertIn("--buckets=768", arguments)
                self.assertIn("--run_inference=true", arguments)
                self.assertTrue(any(arg.startswith("--json_path=") and arg.endswith("/input with spaces.json") for arg in arguments))
                self.assertEqual(settings[:2], ["1", "0"])
                self.assertTrue(settings[2].endswith("/guidance with spaces.npz"))

    def test_new_environment_variable_runs_both_launchers(self):
        self.check_selection({"STAPLEFOLD_PYTHON": "new"}, "new")

    def test_old_environment_variable_remains_a_fallback(self):
        self.check_selection({"STAPLEDFOLD_PYTHON": "legacy"}, "legacy")

    def test_new_environment_variable_takes_precedence(self):
        self.check_selection({"STAPLEFOLD_PYTHON": "new", "STAPLEDFOLD_PYTHON": "legacy"}, "new")

    def test_empty_new_variable_falls_back_to_old(self):
        self.check_selection({"STAPLEFOLD_PYTHON": "", "STAPLEDFOLD_PYTHON": "legacy"}, "legacy")

    def test_missing_interpreter_fails_without_executing_stub(self):
        for script in ("deployment/run_installed_inference.sh", "scripts/run_staplefold_inference.sh"):
            with self.subTest(script=script):
                result, arguments, settings = self.launch(script, {})
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("STAPLEFOLD_PYTHON", result.stderr)
                self.assertEqual(arguments, [])
                self.assertEqual(settings, [])


class OutputReportNaming(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.input = root / "input.json"
        self.input.write_text(json.dumps({"modelSeeds": [7]}), encoding="utf-8")
        self.output = root / "predictions"
        job = self.output / "case"
        sample = job / "seed-7_sample-0"
        sample.mkdir(parents=True)
        for directory, prefix in ((sample, "case_seed-7_sample-0_"), (job, "case_")):
            (directory / (prefix + "model.cif")).write_text("synthetic matched atom signature", encoding="utf-8")
            (directory / (prefix + "summary_confidences.json")).write_text('{"ranking_score": 0.8}', encoding="utf-8")
            (directory / (prefix + "confidences.json")).write_text('{"atom_plddts": [80]}', encoding="utf-8")
        (job / "TERMS_OF_USE.md").write_text("synthetic test terms", encoding="utf-8")
        with (job / "case_ranking_scores.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["seed", "sample", "ranking_score"])
            writer.writerow([7, 0, 0.8])

    def test_new_reports_have_canonical_status_and_matching_checks(self):
        reports = []
        for module in (outputs, load_legacy_checker()):
            report = module.validate(self.input, self.output, samples=1, cif_parser=lambda path: path.read_text())
            self.assertEqual(report["status"], "STAPLEFOLD_OUTPUT_INTEGRITY_PASS")
            self.assertEqual(report["sample_models"], 1)
            self.assertFalse(report["geometry_or_accuracy_validated"])
            self.assertEqual(len(report["files"]), 8)
            reports.append(report)
        self.assertEqual(reports[0], reports[1])

    def test_renamed_report_still_rejects_incomplete_output(self):
        (self.output / "case/seed-7_sample-0/case_seed-7_sample-0_model.cif").unlink()
        for module in (outputs, load_legacy_checker()):
            with self.subTest(module=module.__name__):
                with self.assertRaisesRegex(ValueError, "Missing/empty output"):
                    module.validate(self.input, self.output, samples=1, cif_parser=lambda path: path.read_text())


class RenamedResources(unittest.TestCase):
    def test_registered_runtime_resolves_the_renamed_runner(self):
        path = ROOT / "cases/9GF9/runtime.example.json"
        runtime = json.loads(path.read_text(encoding="utf-8"))
        runner = (path.parent / runtime["af3_runner"]).resolve()
        self.assertTrue(runner.is_file(), str(runner))
        self.assertEqual(runner, (UPSTREAM / "src/alphafold3/run_alphafold.py").resolve())

    def test_packaged_license_patterns_resolve_after_directory_rename(self):
        project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
        patterns = project["tool"]["setuptools"]["license-files"]
        for pattern in patterns:
            with self.subTest(pattern=pattern):
                self.assertTrue(list(ROOT.glob(pattern)), "Missing package license: " + pattern)


if __name__ == "__main__":
    unittest.main()
