from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .config import load_config, load_runtime
from .io import absolute, read_json, require, write_json
from .pipeline import Pipeline, STAGES


def parser():
    ap = argparse.ArgumentParser(prog="staplefold", description="StaPep template construction and modified AF3, through one entry point")
    ap.add_argument("--version", action="version", version=__version__)
    commands = ap.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="Run a single case")
    run.add_argument("--config", type=Path, required=True)
    run.add_argument("--runtime", type=Path)
    run.add_argument("--output", type=Path, required=True)
    run.add_argument("--until", choices=STAGES, default="predict")
    run.add_argument("--resume", action="store_true")
    plan = commands.add_parser("inspect", help="Validate and show normalized configuration without running models")
    plan.add_argument("--config", type=Path, required=True)
    batch = commands.add_parser("batch", help="Run an arbitrary manifest of case configuration files sequentially")
    batch.add_argument("--manifest", type=Path, required=True)
    batch.add_argument("--runtime", type=Path)
    batch.add_argument("--output", type=Path, required=True)
    batch.add_argument("--until", choices=STAGES, default="predict")
    batch.add_argument("--resume", action="store_true")
    batch.add_argument("--keep-going", action="store_true")
    return ap


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.command == "inspect":
            print(json.dumps(load_config(args.config), ensure_ascii=False, indent=2))
            return
        runtime = load_runtime(args.runtime)
        if args.command == "run":
            result = Pipeline(load_config(args.config), runtime, args.output, args.resume).run(args.until)
            print(result["status"])
            return
        manifest_path = args.manifest.resolve()
        manifest = read_json(manifest_path)
        require(isinstance(manifest, dict) and isinstance(manifest.get("cases"), list) and manifest["cases"], "Batch manifest must have a nonempty cases list of configuration paths")
        cases = [load_config(absolute(path, manifest_path.parent)) for path in manifest["cases"]]
        require(len({c["name"] for c in cases}) == len(cases), "Duplicate case names in batch")
        output = args.output.resolve()
        require(not output.exists() or args.resume, "Batch output exists; choose a new directory or --resume")
        require(output.exists() or not args.resume, "--resume requires an existing batch")
        output.mkdir(parents=True, exist_ok=True)
        contract = {"cases": cases, "runtime": runtime}
        contract_path = output / "batch_manifest.json"
        if contract_path.exists():
            require(read_json(contract_path) == contract, "Batch inputs changed")
        else:
            write_json(contract_path, contract)
        results = []
        for c in cases:
            destination = output / c["name"]
            try:
                result = Pipeline(c, runtime, destination, args.resume and destination.exists()).run(args.until)
                results.append({"name": c["name"], "status": result["status"], "completed_through": args.until})
            except Exception as exc:
                results.append({"name": c["name"], "status": "FAILED", "error": str(exc)})
                write_json(output / "batch_status.json", {"cases": results, "complete": False})
                if not args.keep_going:
                    raise
        failed = sum(r["status"] == "FAILED" for r in results)
        write_json(output / "batch_status.json", {"cases": results, "complete": failed == 0, "requested": len(cases), "failed": failed, "prediction_completed": failed == 0 and args.until == "predict"})
        if failed:
            raise RuntimeError(f"{failed}/{len(cases)} batch cases failed; see batch_status.json")
        print("STAPLEFOLD_BATCH_COMPLETE")
    except (OSError, ValueError, RuntimeError, KeyError) as exc:
        print(f"staplefold: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc


if __name__ == "__main__":
    main()
