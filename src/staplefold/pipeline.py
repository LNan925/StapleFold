"""Explicit per-run state; no cluster/campaign constants or in-process ML imports."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path

from .config import ASSETS
from .inference import environment
from .inputs import assemble
from .io import object_hash, read_json, require, sha256, write_json

STAGES = ("template", "prepare", "features", "predict")


def now():
    return datetime.now(timezone.utc).isoformat()


def source_fingerprint():
    root = Path(__file__).parent
    files = sorted(root.rglob("*.py")) + sorted(ASSETS.rglob("*.cif")) + sorted((ASSETS / "parameters").glob("*"))
    return {str(p.relative_to(root)): sha256(p) for p in files if p.is_file()}


def external_fingerprint(config, runtime):
    paths = []
    if config["template"]["source"] == "existing":
        paths.append(config["template"]["pdb"])
    if runtime.get("af3_runner"):
        paths.append(runtime["af3_runner"])
    if runtime.get("parameters_dir"):
        paths.extend(str(p) for p in sorted(Path(runtime["parameters_dir"]).iterdir()) if p.is_file())
    if runtime.get("graph_parameters_dir"):
        paths.extend(str(Path(runtime["graph_parameters_dir"]) / name) for name in ("peptide.prmtop", "peptide.inpcrd", "atom_mapping.json", "sequence_built.sdf", "parameter_audit.json"))
    return {str(p): sha256(p) for p in paths}


def validate_runtime(config, runtime, until):
    if config["template"]["source"] == "stapep":
        if config["template"]["backend"] == "molecular_graph":
            require(runtime.get("graph_parameters_dir") and (Path(runtime["graph_parameters_dir"]) / "parameter_audit.json").is_file(), "Registered graph parameters have not passed the parameter audit")
        for key in ("stapep_python", "amberhome"):
            require(key in runtime and Path(runtime[key]).exists(), f"Missing runtime.{key}")
        require((Path(runtime["amberhome"]) / "bin/tleap").is_file(), "AmberTools tleap not found under runtime.amberhome")
        if config["template"]["initialization"] == "esmfold":
            require(runtime.get("esmfold_model") and Path(runtime["esmfold_model"]).is_dir(), "ESMFold initialization requires runtime.esmfold_model")
    if STAGES.index(until) >= STAGES.index("features"):
        require(runtime.get("af3_python") and Path(runtime["af3_python"]).is_file(), "Missing runtime.af3_python")
    if until == "predict":
        for key in ("af3_runner", "model_dir"):
            require(key in runtime and Path(runtime[key]).exists(), f"Missing runtime.{key}")
    if runtime.get("data_pipeline", {}).get("enabled"):
        for key in ("af3_python", "af3_runner"):
            require(key in runtime and Path(runtime[key]).is_file(), f"Data pipeline requires runtime.{key}")


class Pipeline:
    def __init__(self, config, runtime, output, resume=False):
        self.config, self.runtime = config, runtime
        self.output = Path(output).resolve()
        self.resume = resume
        self.events = []

    def emit(self, stage, status, **details):
        event = {"time": now(), "stage": stage, "status": status, **details}
        self.events.append(event)
        with (self.output / "events.jsonl").open("a", encoding="utf-8") as stream:
            import json
            stream.write(json.dumps(event, ensure_ascii=False) + "\n")
        print(f"[{self.config['name']}] {stage}: {status}", flush=True)

    def receipt(self, stage):
        return self.output / stage / "receipt.json"

    def existing(self, stage):
        receipt = self.receipt(stage)
        if not receipt.exists():
            return None
        data = read_json(receipt)
        for path, expected in data["files"].items():
            require(sha256(self.output / path) == expected, f"Completed {stage} artifact changed: {path}")
        self.emit(stage, "REUSED_VERIFIED")
        return data["result"]

    def finish(self, stage, attempt, result):
        files = {str(p.relative_to(self.output)): sha256(p) for p in sorted(attempt.rglob("*")) if p.is_file()}
        require(bool(files), f"Stage {stage} produced no artifacts")
        write_json(self.receipt(stage), {"status": "COMPLETE", "time": now(), "attempt": str(attempt.relative_to(self.output)), "result": result, "files": files})
        self.emit(stage, "COMPLETE")
        return result

    def stage(self, stage, operation):
        done = self.existing(stage)
        if done is not None:
            return done
        parent = self.output / stage
        parent.mkdir(exist_ok=True)
        attempt = parent / f"attempt_{len(list(parent.glob('attempt_*')))+1:03d}"
        require(not attempt.exists(), f"Attempt path already exists: {attempt}")
        self.emit(stage, "STARTED", attempt=str(attempt))
        result = operation(attempt)
        return self.finish(stage, attempt, result)

    def worker(self, stage, output, **inputs):
        require(stage in ("template", "features", "data", "predict"), "Unknown worker stage")
        request = {"config": self.config, "runtime": self.runtime, "output": str(output), **inputs}
        request_path = self.output / "requests" / (stage + "_" + output.name + ".json")
        write_json(request_path, request)
        python = self.runtime["stapep_python" if stage == "template" else "af3_python"]
        command = [python, "-u", str(Path(__file__).with_name("worker.py")), stage, "--request", str(request_path)]
        env = environment(self.runtime, backend="stapep" if stage == "template" else "af3")
        # Features are CPU-only. GPU allocation is needed only for template
        # generation configured for CUDA and for the actual AF3 prediction.
        if stage in ("features", "data"):
            env["JAX_PLATFORMS"] = "cpu"
        elif stage == "predict":
            env.pop("JAX_PLATFORMS", None)
        if stage == "template":
            env.setdefault("HF_HUB_OFFLINE", "1")
            env.setdefault("TRANSFORMERS_OFFLINE", "1")
        log = self.output / "logs" / f"{stage}_{output.name}.log"
        print(f"  log: {log}", flush=True)
        with log.open("w", encoding="utf-8") as stream:
            process = subprocess.run(command, env=env, stdout=stream, stderr=subprocess.STDOUT)
        if process.returncode:
            tail = log.read_text(encoding="utf-8", errors="replace").splitlines()[-12:]
            raise RuntimeError(f"{stage} worker failed (exit {process.returncode}); log={log}\n" + "\n".join(tail))
        return read_json(output / "result.json")

    def run(self, until="predict"):
        require(until in STAGES, "Unknown stopping stage")
        validate_runtime(self.config, self.runtime, until)
        existed = self.output.exists()
        require(not existed or self.resume, "Output directory exists; use --resume with unchanged inputs or choose a new directory")
        require(existed or not self.resume, "--resume requires an existing run directory")
        if not existed:
            self.output.mkdir(parents=True)
        lock = self.output / ".run.lock"
        try:
            descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError as exc:
            raise RuntimeError(f"Run is locked: {lock}; verify no process is using it before removing a stale lock") from exc
        os.close(descriptor)
        try:
            contract = {"config": self.config, "runtime": self.runtime, "source_files": source_fingerprint(), "external_files": external_fingerprint(self.config, self.runtime)}
            contract["identity_sha256"] = object_hash(contract)
            manifest = self.output / "run_manifest.json"
            if existed:
                require(manifest.exists() and read_json(manifest)["identity_sha256"] == contract["identity_sha256"], "Resume refused: configuration, runtime, source or input files changed")
            else:
                write_json(manifest, contract)
            for name in ("logs", "requests"):
                (self.output / name).mkdir(exist_ok=True)
            def template_operation(attempt):
                if self.config["template"]["source"] == "stapep":
                    return self.worker("template", attempt)
                attempt.mkdir()
                path = attempt / "template.pdb"
                shutil.copyfile(self.config["template"]["pdb"], path)
                result = {"status": "STAPLEFOLD_EXISTING_TEMPLATE_IMPORTED", "pdb": str(path), "sha256": sha256(path), "provenance": self.config["template"]["provenance"], "new_stapep_generation": False}
                write_json(attempt / "result.json", result)
                return result
            template = self.stage("template", template_operation)
            if until == "template":
                return self.complete(until, template)
            def prepare_operation(attempt):
                assemble(self.config, template["pdb"], attempt)
                result = {"status": "STAPLEFOLD_INPUT_PREPARED", "input": str(attempt / "input.json"), "reference": str(attempt / "reference.json")}
                write_json(attempt / "result.json", result)
                return result
            prepared = self.stage("prepare", prepare_operation)
            if until == "prepare":
                return self.complete(until, prepared)
            input_path = prepared["input"]
            if self.runtime.get("data_pipeline", {}).get("enabled"):
                processed = self.stage("data", lambda attempt: self.worker("data", attempt, input=input_path))
                input_path = processed["input"]
            features = self.stage("features", lambda attempt: self.worker("features", attempt, input=input_path, reference=prepared["reference"]))
            if until == "features":
                return self.complete(until, features)
            feature_dir = self.output / read_json(self.receipt("features"))["attempt"]
            result = self.stage("predict", lambda attempt: self.worker("predict", attempt, input=input_path, guidance=str(feature_dir / "guidance.npz"), feature_summary=str(feature_dir / "feature_summary.json")))
            return self.complete(until, result)
        except Exception as exc:
            write_json(self.output / "status.json", {"status": "FAILED", "time": now(), "error": str(exc), "traceback": traceback.format_exc()})
            raise
        finally:
            lock.unlink(missing_ok=True)

    def complete(self, until, result):
        status = {"status": "STAPLEFOLD_RUN_COMPLETE" if until == "predict" else "STAPLEFOLD_STAGE_COMPLETE", "completed_through": until, "time": now(), "prediction_completed": until == "predict", "result": result}
        write_json(self.output / "status.json", status)
        return status
