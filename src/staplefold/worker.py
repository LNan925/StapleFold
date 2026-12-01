"""Subprocess entry point: heavy imports occur only in the selected environment."""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from staplefold.io import read_json, require, sha256, write_json


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("template", "features", "data", "predict"))
    parser.add_argument("--request", required=True, type=Path)
    args = parser.parse_args()
    require(sys.flags.optimize == 0, "Do not run scientific workers with Python -O")
    request = read_json(args.request)
    config, runtime = request["config"], request["runtime"]
    if args.stage == "template":
        from staplefold.template_protocol import validate_template_settings, strict_external_files
        require(config["template"]["source"] == "stapep", "Template workers generate strict StaPep templates only; existing templates use the explicit import path")
        validate_template_settings(config["template"])
        # Repeat immutable scientific checks in the actual heavy environment.
        strict_external_files(config, runtime)
        for module_path in reversed(runtime.get("stapep_module_paths", [])):
            require(Path(module_path).is_dir(), f"StaPep module path does not exist: {module_path}")
            sys.path.insert(0, module_path)
        from staplefold.backends.strict_template import generate
        settings = dict(config["template"])
        settings.update(amberhome=runtime["amberhome"], esmfold_model=runtime.get("esmfold_model"))
        os.environ["AMBERHOME"] = settings["amberhome"]
        os.environ["PATH"] = str(Path(settings["amberhome"]) / "bin") + os.pathsep + os.environ.get("PATH", "")
        settings["graph_parameters_dir"] = runtime["graph_parameters_dir"]
        template = generate(config, settings, Path(request["output"]))
        result = {"status": "STAPLEFOLD_TEMPLATE_PASS", "pdb": str(template), "sha256": sha256(template), "settings": settings}
    elif args.stage == "features":
        from staplefold.backends.features import generate
        result = generate(request["input"], request["reference"], request["output"], config)
    elif args.stage == "data":
        from staplefold.inference import process_data
        result = process_data(request)
    else:
        from staplefold.inference import predict
        result = predict(request)
    write_json(Path(request["output"]) / "result.json", result)
    print(result["status"], flush=True)


if __name__ == "__main__":
    main()
