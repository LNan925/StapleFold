#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path


def require_file(path: Path, label: str) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"Missing {label}: {path}")
    return path


def run(cmd, log_path: Path, env=None, cwd=None):
    log_path.parent.mkdir(parents=True, exist_ok=True)

    print("\n===== RUN =====")
    print(" ".join(str(x) for x in cmd))
    print("LOG =", log_path)

    p = subprocess.run(
        [str(x) for x in cmd],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        env=env,
        cwd=str(cwd) if cwd else None,
    )

    log_path.write_text(p.stdout)
    print(p.stdout)

    if p.returncode != 0:
        raise RuntimeError(f"Command failed with code {p.returncode}. See {log_path}")

    return p


def find_data_json(out_dir: Path) -> Path:
    candidates = sorted(out_dir.glob("**/*data.json"))
    if not candidates:
        raise FileNotFoundError(f"No *data.json found under {out_dir}")
    if len(candidates) > 1:
        print("[WARNING] multiple data.json candidates; using first:")
        for c in candidates:
            print(" ", c)
    return candidates[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    ap.add_argument("--json_path", required=True)
    ap.add_argument("--template_cif", required=True)
    ap.add_argument("--case_py", required=True)
    ap.add_argument("--stapep_template_root", default="/data/LN_project/stapep_template")
    ap.add_argument("--af3_root", default="/data/LN_project/af3_staple")
    ap.add_argument("--af3_code", default="/data/LN_project/af3_staple/src/alphafold3")
    ap.add_argument("--db_dir", default="/data/alphafold3_data/public_databases")
    ap.add_argument("--model_dir", default="/home/login/Documents/pycharmprojects/zhr/alphafold3/models")
    ap.add_argument("--output_dir", default="")
    ap.add_argument("--npz_out_dir", default="")
    ap.add_argument("--chain", default="B")
    ap.add_argument("--root_repeat", type=int, default=6)
    ap.add_argument("--middle_repeat", type=int, default=1)
    args = ap.parse_args()

    af3_root = Path(args.af3_root).resolve()
    af3_code = Path(args.af3_code).resolve()
    json_path = require_file(Path(args.json_path).resolve(), "AF3 input JSON")
    template_cif = require_file(Path(args.template_cif).resolve(), "template CIF")
    case_py = require_file(Path(args.case_py).resolve(), "case.py")
    db_dir = Path(args.db_dir).resolve()
    model_dir = Path(args.model_dir).resolve()

    require_file(af3_code / "run_alphafold.py", "run_alphafold.py")
    require_file(af3_root / "scripts/build_v93b_root_weighted_npz_from_data_json.py", "build_v93b_root_weighted_npz_from_data_json.py")

    out_dir = (
        Path(args.output_dir).resolve()
        if args.output_dir
        else af3_root / "outputs" / args.case / f"data_only_{json_path.stem}"
    )
    log_dir = af3_root / "logs" / args.case
    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)

    npz_out_dir = (
        Path(args.npz_out_dir).resolve()
        if args.npz_out_dir
        else Path(args.stapep_template_root).resolve() / "structure" / args.case / "12_fragment_guidance"
    )
    npz_out_dir.mkdir(parents=True, exist_ok=True)

    py = Path(sys.executable).resolve()
    af3_bin = py.parent

    run_alphafold_text = (af3_code / "run_alphafold.py").read_text(errors="replace")
    binary_flags = []
    for flag_name, exe_name in [
        ("jackhmmer_binary_path", "jackhmmer"),
        ("hmmsearch_binary_path", "hmmsearch"),
        ("hmmbuild_binary_path", "hmmbuild"),
        ("hmmalign_binary_path", "hmmalign"),
        ("nhmmer_binary_path", "nhmmer"),
    ]:
        exe = af3_bin / exe_name
        if flag_name in run_alphafold_text:
            if not exe.is_file():
                raise FileNotFoundError(
                    f"run_alphafold.py supports --{flag_name}, "
                    f"but executable is missing: {exe}"
                )
            binary_flags.extend([f"--{flag_name}", str(exe)])

    env = os.environ.copy()
    env["PATH"] = str(af3_bin) + os.pathsep + env.get("PATH", "")
    env["PYTHONPATH"] = str(af3_code / "src") + os.pathsep + env.get("PYTHONPATH", "")
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["XLA_PYTHON_CLIENT_MEM_FRACTION"] = "0.12"

    py = Path(sys.executable).resolve()
    af3_bin = py.parent

    run_alphafold_text = (af3_code / "run_alphafold.py").read_text(errors="replace")
    binary_flags = []
    for flag_name, exe_name in [
        ("jackhmmer_binary_path", "jackhmmer"),
        ("hmmsearch_binary_path", "hmmsearch"),
        ("hmmbuild_binary_path", "hmmbuild"),
        ("hmmalign_binary_path", "hmmalign"),
        ("nhmmer_binary_path", "nhmmer"),
    ]:
        exe = af3_bin / exe_name
        if flag_name in run_alphafold_text:
            if not exe.is_file():
                raise FileNotFoundError(
                    f"run_alphafold.py supports --{flag_name}, "
                    f"but executable is missing: {exe}"
                )
            binary_flags.extend([f"--{flag_name}", str(exe)])

    print("===== AF3-Staple data-only + NPZ =====")
    print("python =", py)
    print("case =", args.case)
    print("json_path =", json_path)
    print("template_cif =", template_cif)
    print("af3_bin =", af3_bin)
    print("binary_flags =", binary_flags)
    print("case_py =", case_py)
    print("out_dir =", out_dir)
    print("npz_out_dir =", npz_out_dir)

    run(
        [
            py,
            af3_code / "run_alphafold.py",
            *binary_flags,
            "--json_path", json_path,
            "--db_dir", db_dir,
            "--model_dir", model_dir,
            "--output_dir", out_dir,
            "--norun_inference",
        ],
        log_dir / f"01_data_only_{json_path.stem}.log",
        env=env,
        cwd=af3_code,
    )

    data_json = find_data_json(out_dir)

    run(
        [
            py,
            af3_root / "scripts/build_v93b_root_weighted_npz_from_data_json.py",
            "--case", args.case,
            "--data_json", data_json,
            "--template_cif", template_cif,
            "--case_py", case_py,
            "--out_dir", npz_out_dir,
            "--stapep_template_root", args.stapep_template_root,
            "--chain", args.chain,
            "--root_repeat", str(args.root_repeat),
            "--middle_repeat", str(args.middle_repeat),
        ],
        log_dir / f"02_build_v93b_root_weighted_npz_{json_path.stem}.log",
        env=env,
        cwd=af3_root,
    )

    print("\n===== FINAL SUCCESS =====")
    print("data_json =", data_json)
    print("npz_out_dir =", npz_out_dir)
    print("logs =", log_dir)


if __name__ == "__main__":
    main()
