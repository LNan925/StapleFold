from __future__ import annotations

import os
import subprocess
from pathlib import Path

from .io import read_json, require, sha256, write_json


def environment(runtime, guidance=None, backend=None):
    env = dict(os.environ)
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    for key in list(env):
        if key.startswith("AF3_HF3_"):
            env.pop(key)
    env.update({str(k): str(v) for k, v in runtime.get("environment", {}).items()})
    if backend:
        env.update({str(k): str(v) for k, v in runtime.get(backend + "_environment", {}).items()})
    env.update(PYTHONNOUSERSITE="1", PYTHONOPTIMIZE="0", XLA_PYTHON_CLIENT_PREALLOCATE="false")
    if guidance is not None:
        options, npz = guidance
        env.update({"AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ": str(Path(npz).resolve()), "AF3_HF3_V9_ENABLE": "1" if options.get("enabled", True) else "0", "AF3_HF3_EXTRA_COV_ENABLE": "0", "AF3_HF3_V9_LOCAL_FRAME": "0", "AF3_HF3_V9_GROUP_CROSSLINK_ENABLE": "0", "AF3_HF3_V9_SCHEDULE": "late_window", "AF3_HF3_V9_LATE_WINDOW_START": str(options["late_window_start"]), "AF3_HF3_V9_BETA_MAX": str(options["beta_max"]), "AF3_HF3_V9_BETA_MIN": "0.0", "AF3_HF3_V9_BETA_POWER": "1.0", "AF3_HF3_V9_MAX_STEP": str(options["max_step"]), "AF3_HF3_V10_TOPOLOGY_ENABLE": "0", "AF3_HF3_V11_ENABLE": "0"})
    return env


def prediction_command(runtime, config, input_path, output_path, bucket):
    for key in ("af3_python", "af3_runner", "model_dir"):
        require(key in runtime and Path(runtime[key]).exists(), f"Missing runtime.{key}")
    return [runtime["af3_python"], "-u", runtime["af3_runner"], f"--json_path={input_path}", f"--output_dir={output_path}", f"--model_dir={runtime['model_dir']}", "--run_data_pipeline=false", "--run_inference=true", f"--num_diffusion_samples={config['af3']['num_samples']}", f"--num_recycles={config['af3']['num_recycles']}", f"--buckets={bucket}"]


def predict(request):
    import jax
    from alphafold3.common import folding_input
    from alphafold3.model.network import diffusion_head
    output = Path(request["output"])
    output.mkdir(parents=True, exist_ok=False)
    runtime, config = request["runtime"], request["config"]
    summary = read_json(request["feature_summary"])
    require(sha256(request["input"]) == summary["input_sha256"] and sha256(request["guidance"]) == summary["npz_sha256"], "Prediction input/guidance changed after feature checks")
    require(any(d.platform == "gpu" for d in jax.devices()), "AF3 prediction requires an allocated JAX GPU")
    for name, module in (("folding_input", folding_input), ("diffusion_head", diffusion_head)):
        require(sha256(module.__file__) == summary["runtime_sources"][name]["sha256"], f"AF3 {name} changed after feature checks")
    command = prediction_command(runtime, config, request["input"], output / "predictions", summary["selected_bucket"])
    write_json(output / "invocation.json", {"command": command, "input_sha256": summary["input_sha256"], "guidance_sha256": summary["npz_sha256"], "devices": [str(d) for d in jax.devices()], "af3_runner_sha256": sha256(runtime["af3_runner"]), "guidance_enabled": config["guidance"].get("enabled", True)})
    subprocess.run(command, env=environment(runtime, (config["guidance"], request["guidance"]), backend="af3"), check=True)
    from .backends.outputs import validate
    result = validate(Path(request["input"]), output / "predictions", samples=config["af3"]["num_samples"])
    write_json(output / "output_validation.json", result)
    return {"status": "STAPLEFOLD_PREDICTION_OUTPUTS_PASS", "predictions": str(output / "predictions"), "sample_models": result["sample_models"], "geometry_or_accuracy_validated": False}


def process_data(request):
    runtime = request["runtime"]
    output = Path(request["output"])
    output.mkdir(parents=True, exist_ok=False)
    # These options are explicit AF3 flags, passed without a shell.
    args = runtime.get("data_pipeline", {}).get("arguments", {})
    require(isinstance(args, dict), "runtime.data_pipeline.arguments must be an object")
    forbidden = {"json_path", "input_dir", "output_dir", "run_data_pipeline", "run_inference", "model_dir"}
    require(not (set(args) & forbidden), "Data-pipeline arguments cannot override input/output or run modes")
    import re
    require(all(re.fullmatch(r"[a-z][a-z0-9_]*", k) for k in args), "Invalid data-pipeline flag name")
    command = [runtime["af3_python"], "-u", runtime["af3_runner"], f"--json_path={request['input']}", f"--output_dir={output}", "--run_data_pipeline=true", "--run_inference=false"]
    command.extend(f"--{k}={str(v).lower() if isinstance(v, bool) else v}" for k, v in args.items())
    subprocess.run(command, env=environment(runtime, backend="af3"), check=True)
    candidates = list(output.rglob("*_data.json"))
    require(len(candidates) == 1, "Expected exactly one processed AF3 *_data.json")
    before, after = read_json(request["input"]), read_json(candidates[0])
    require(before["modelSeeds"] == after["modelSeeds"] and before["extraCovalentAtomPairs"] == after["extraCovalentAtomPairs"], "Data pipeline changed seeds or covalent metadata")
    require(before["bondedAtomPairs"] == after["bondedAtomPairs"], "Data pipeline changed bond definitions")
    return {"status": "STAPLEFOLD_DATA_PIPELINE_PASS", "input": str(candidates[0])}
