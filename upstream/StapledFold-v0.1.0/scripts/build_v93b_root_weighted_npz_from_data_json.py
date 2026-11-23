#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import subprocess
import sys
from pathlib import Path


def load_case_config(case_file: Path):
    spec = importlib.util.spec_from_file_location("case_config", str(case_file))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load case config: {case_file}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def require_file(path: Path, label: str) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"Missing {label}: {path}")
    return path


def run(cmd, log_path: Path):
    log_path.parent.mkdir(parents=True, exist_ok=True)

    print("\n===== RUN =====")
    print(" ".join(str(x) for x in cmd))
    print("LOG =", log_path)

    p = subprocess.run(
        [str(x) for x in cmd],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )

    log_path.write_text(p.stdout)
    print(p.stdout)

    if p.returncode != 0:
        raise RuntimeError(f"Command failed with code {p.returncode}. See {log_path}")

    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--data_json", required=True)
    ap.add_argument("--template_cif", required=True)
    ap.add_argument("--case_py", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--stapep_template_root", default="/data/LN_project/stapep_template")
    ap.add_argument("--chain", default="B")
    ap.add_argument("--root_repeat", type=int, default=6)
    ap.add_argument("--middle_repeat", type=int, default=1)
    args = ap.parse_args()

    af3_root = Path("/data/LN_project/af3_staple").resolve()
    stapep_root = Path(args.stapep_template_root).resolve()

    data_json = require_file(Path(args.data_json).resolve(), "AF3 data.json")
    template_cif = require_file(Path(args.template_cif).resolve(), "template CIF")
    case_py = require_file(Path(args.case_py).resolve(), "case config py")
    out_dir = Path(args.out_dir).resolve()
    logs_dir = out_dir / "logs"
    out_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    case = load_case_config(case_py)
    tb = case.TARGET_BOND

    res1 = int(tb["res1"])
    res2 = int(tb["res2"])
    res_start = min(res1, res2)
    res_end = max(res1, res2)

    atom1 = tb["atom1"]
    atom2 = tb["atom2"]
    target_dist = float(tb["target_dist"])

    token_csv = out_dir / f"{args.case}_token_atom_table.csv"
    token_json = out_dir / f"{args.case}_token_atom_table_summary.json"

    base_npz = out_dir / f"{args.case}_v93b_B{res1}_B{res2}_fragment_guidance_targets.npz"
    base_summary = out_dir / f"{args.case}_v93b_B{res1}_B{res2}_fragment_guidance_targets.summary.json"
    specs_csv = out_dir / f"{args.case}_v93b_B{res1}_B{res2}_fragment_guidance_targets.specs.csv"

    weighted_npz = out_dir / f"{args.case}_v93b_B{res1}_B{res2}_root_weighted_r{args.root_repeat}_fragment_guidance_targets.npz"
    weighted_summary = out_dir / f"{args.case}_v93b_B{res1}_B{res2}_root_weighted_r{args.root_repeat}_fragment_guidance_targets.summary.json"

    require_file(af3_root / "scripts/dump_token_atom_table_generic.py", "dump_token_atom_table_generic.py")
    require_file(stapep_root / "pipeline/tools/build_v93b_fragment_guidance_npz_generic.py", "build_v93b_fragment_guidance_npz_generic.py")
    require_file(stapep_root / "pipeline/tools/reweight_v93b_anchor_npz.py", "reweight_v93b_anchor_npz.py")

    # 1. Dump token table from AF3 data.json.
    run(
        [
            sys.executable,
            af3_root / "scripts/dump_token_atom_table_generic.py",
            "--json_path", data_json,
            "--out_csv", token_csv,
            "--out_json", token_json,
            "--print_chain", args.chain,
            "--print_atoms", "N,CA,C,O,C1,C2,C3,C4,C5,C7,C8,C9,N1,N2,N3,N4,O3",
        ],
        logs_dir / f"01_dump_{args.case}_token_atom_table.log",
    )

    # 2. Build generic V9.3B fragment NPZ.
    run(
        [
            sys.executable,
            stapep_root / "pipeline/tools/build_v93b_fragment_guidance_npz_generic.py",
            "--token_table_csv", token_csv,
            "--template_cif", template_cif,
            "--output_npz", base_npz,
            "--output_json", base_summary,
            "--output_csv", specs_csv,
            "--chain", args.chain,
            "--res_start", str(res_start),
            "--res_end", str(res_end),
            "--target_residues", f"{res1},{res2}",
            "--endpoint1", f"{res1}:{atom1}",
            "--endpoint2", f"{res2}:{atom2}",
            "--target_dist", str(target_dist),
            "--sidechain_weight", "1.0",
            "--endpoint_weight", "2.0",
        ],
        logs_dir / f"02_build_{args.case}_v93b_fragment_npz.log",
    )

    # 3. Root-weighted-r6 anchor reweighting.
    run(
        [
            sys.executable,
            stapep_root / "pipeline/tools/reweight_v93b_anchor_npz.py",
            "--input_npz", base_npz,
            "--specs_csv", specs_csv,
            "--output_npz", weighted_npz,
            "--output_json", weighted_summary,
            "--root_residues", f"{res1},{res2}",
            "--root_repeat", str(args.root_repeat),
            "--middle_repeat", str(args.middle_repeat),
        ],
        logs_dir / f"03_reweight_{args.case}_v93b_root_weighted_r{args.root_repeat}.log",
    )

    manifest = out_dir / f"{args.case}_v93b_root_weighted_npz_manifest.txt"
    manifest.write_text(
        "\n".join([
            f"case: {args.case}",
            f"chain: {args.chain}",
            f"data_json: {data_json}",
            f"template_cif: {template_cif}",
            f"case_py: {case_py}",
            f"res1: {res1}",
            f"res2: {res2}",
            f"endpoint1: {res1}:{atom1}",
            f"endpoint2: {res2}:{atom2}",
            f"target_dist: {target_dist}",
            f"token_csv: {token_csv}",
            f"base_npz: {base_npz}",
            f"specs_csv: {specs_csv}",
            f"weighted_npz: {weighted_npz}",
            f"root_repeat: {args.root_repeat}",
            f"middle_repeat: {args.middle_repeat}",
            "",
        ]) + "\n"
    )

    print("\n===== FINAL SUCCESS =====")
    print("token_csv =", token_csv)
    print("base_npz =", base_npz)
    print("weighted_npz =", weighted_npz)
    print("manifest =", manifest)


if __name__ == "__main__":
    main()
