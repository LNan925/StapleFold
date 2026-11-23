#!/usr/bin/env python3
"""
Dump AF3 token-row / atom-slot mapping table from a fold input JSON or data JSON.

Purpose:
  Build a generic bridge from AF3 featurisation to V9/V9.3B fragment guidance.

Output CSV columns:
  token_row
  token_index
  asym_id
  chain_id
  residue_index
  atom_slot
  atom_name
  ref_mask
  is_extra_cov_endpoint
  endpoint_label
  ref_x/ref_y/ref_z if available

This script does not modify AF3 source code.
"""

from __future__ import annotations

import argparse
import inspect
import csv
import dataclasses
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation


def decode_atom_name_chars(x: Any) -> str:
    arr = np.asarray(x)

    if arr.dtype.kind in {"U", "S", "O"}:
        return "".join(str(v) for v in arr).strip()

    if np.issubdtype(arr.dtype, np.integer):
        chars = []
        for v in arr.reshape(-1):
            v = int(v)
            if v > 0:
                # AF3 内部 ref_atom_name_chars 通常存的是 ord(char)-32
                chars.append(chr(v + 32))
        return "".join(chars).strip()

    return str(arr).strip()


def to_np(x: Any) -> np.ndarray:
    return np.asarray(x)


def chain_id_list_from_fold_input(fold_input) -> list[str]:
    chain_ids: list[str] = []

    for chain in fold_input.chains:
        cid = chain.id

        if isinstance(cid, str):
            chain_ids.append(cid)
        elif isinstance(cid, (tuple, list)):
            chain_ids.extend(str(x) for x in cid)
        else:
            chain_ids.append(str(cid))

    return chain_ids


def build_asym_to_chain_id(fold_input) -> dict[int, str]:
    """
    In the current AF3-HF3 cases:
      asym_id=1 -> chain A
      asym_id=2 -> chain B

    We still infer it from fold_input.chains rather than hard-coding A/B.
    """
    chain_ids = chain_id_list_from_fold_input(fold_input)
    return {i + 1: cid for i, cid in enumerate(chain_ids)}



def _normalize_extra_cov(item):
    if len(item) == 5:
        return tuple(item)
    if len(item) == 4:
        return (*item, None)
    raise ValueError(f"Unexpected extra covalent record: {item!r}")

def parse_extra_cov_endpoints(fold_input) -> dict[tuple[str, int, str], str]:
    endpoints: dict[tuple[str, int, str], str] = {}

    for pair_i, item in enumerate(fold_input.extra_covalent_atom_pairs):
        atom1, atom2, target_dist, bond_type, bond_order = _normalize_extra_cov(item)

        for side, atom in [("left", atom1), ("right", atom2)]:
            chain_id, resi, atom_name = atom
            key = (str(chain_id), int(resi), str(atom_name))
            endpoints[key] = (
                f"pair{pair_i}_{side};target={float(target_dist):.3f};"
                f"bondType={bond_type}"
            )

    return endpoints


def get_optional_ref_positions(batch: dict[str, Any]) -> np.ndarray | None:
    """
    Different AF3/HF3 snapshots may use different names.
    We dump coordinates if one of these arrays exists.
    """
    for key in [
        "ref_pos",
        "ref_positions",
        "ref_atom_pos",
        "ref_atom_positions",
        "ref_coords",
    ]:
        if key in batch:
            arr = np.asarray(batch[key])
            if arr.ndim == 3 and arr.shape[-1] == 3:
                return arr
    return None


def write_csv(rows: list[dict[str, Any]], out_csv: Path) -> None:
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = [
        "token_row",
        "token_index",
        "asym_id",
        "chain_id",
        "residue_index",
        "atom_slot",
        "atom_name",
        "ref_mask",
        "is_extra_cov_endpoint",
        "endpoint_label",
        "ref_x",
        "ref_y",
        "ref_z",
    ]

    with out_csv.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def make_rows(batch: dict[str, Any], fold_input) -> list[dict[str, Any]]:
    required = ["asym_id", "residue_index", "ref_atom_name_chars", "ref_mask"]

    missing = [k for k in required if k not in batch]
    if missing:
        raise RuntimeError(f"Batch missing required keys: {missing}")

    asym = to_np(batch["asym_id"])
    residue_index = to_np(batch["residue_index"])
    token_index = to_np(batch["token_index"]) if "token_index" in batch else np.arange(len(asym))
    ref_names = to_np(batch["ref_atom_name_chars"])
    ref_mask = to_np(batch["ref_mask"])
    ref_pos = get_optional_ref_positions(batch)

    if ref_names.ndim < 3:
        raise RuntimeError(f"ref_atom_name_chars has unexpected shape: {ref_names.shape}")
    if ref_mask.ndim < 2:
        raise RuntimeError(f"ref_mask has unexpected shape: {ref_mask.shape}")

    asym_to_chain = build_asym_to_chain_id(fold_input)
    extra_cov_endpoints = parse_extra_cov_endpoints(fold_input)

    rows: list[dict[str, Any]] = []

    num_tokens = len(asym)
    num_slots = ref_names.shape[1]

    for token_row in range(num_tokens):
        asym_id = int(asym[token_row])
        chain_id = asym_to_chain.get(asym_id, f"ASYM{asym_id}")
        resi = int(residue_index[token_row])
        tok_idx = int(token_index[token_row])

        for atom_slot in range(num_slots):
            mask_value = int(ref_mask[token_row, atom_slot])
            if mask_value == 0:
                continue

            atom_name = decode_atom_name_chars(ref_names[token_row, atom_slot])
            if not atom_name:
                continue

            endpoint_key = (chain_id, resi, atom_name)
            endpoint_label = extra_cov_endpoints.get(endpoint_key, "")

            if ref_pos is not None:
                xyz = ref_pos[token_row, atom_slot]
                ref_x = f"{float(xyz[0]):.6f}"
                ref_y = f"{float(xyz[1]):.6f}"
                ref_z = f"{float(xyz[2]):.6f}"
            else:
                ref_x = ref_y = ref_z = ""

            rows.append(
                {
                    "token_row": token_row,
                    "token_index": tok_idx,
                    "asym_id": asym_id,
                    "chain_id": chain_id,
                    "residue_index": resi,
                    "atom_slot": atom_slot,
                    "atom_name": atom_name,
                    "ref_mask": mask_value,
                    "is_extra_cov_endpoint": "YES" if endpoint_label else "NO",
                    "endpoint_label": endpoint_label,
                    "ref_x": ref_x,
                    "ref_y": ref_y,
                    "ref_z": ref_z,
                }
            )

    return rows


def write_summary(
    out_json: Path,
    args,
    fold_input,
    batch: dict[str, Any],
    rows: list[dict[str, Any]],
) -> None:
    out_json.parent.mkdir(parents=True, exist_ok=True)

    chain_counts = Counter(r["chain_id"] for r in rows)
    token_counts = Counter()
    for r in rows:
        token_counts[(r["chain_id"], int(r["residue_index"]))] += 1

    endpoint_rows = [
        r for r in rows if r["is_extra_cov_endpoint"] == "YES"
    ]

    summary = {
        "json_path": str(Path(args.json_path).resolve()),
        "name": fold_input.name,
        "rng_seeds": list(fold_input.rng_seeds),
        "chains": [
            {"id": str(c.id), "length": len(c), "type": type(c).__name__}
            for c in fold_input.chains
        ],
        "asym_to_chain_id": build_asym_to_chain_id(fold_input),
        "num_batches": 1,
        "num_tokens": int(np.asarray(batch["asym_id"]).shape[0]),
        "num_atom_rows": len(rows),
        "num_atom_rows_by_chain": dict(chain_counts),
        "extra_covalent_atom_pairs": [
            {
                "atom1": list(atom1),
                "atom2": list(atom2),
                "target_distance": float(target_distance),
                "bond_type": str(bond_type),
                "bond_order": bond_order,
            }
            for atom1, atom2, target_distance, bond_type, bond_order
            in map(_normalize_extra_cov, fold_input.extra_covalent_atom_pairs)
        ],
        "extra_cov_endpoint_rows": endpoint_rows,
        "batch_keys": sorted(batch.keys()),
        "out_csv": str(Path(args.out_csv).resolve()),
    }

    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")


def print_selected(rows: list[dict[str, Any]], print_chain: str, print_atoms: set[str]) -> None:
    if not print_chain and not print_atoms:
        return

    print("===== selected token atom rows =====")
    for r in rows:
        if print_chain and r["chain_id"] != print_chain:
            continue
        if print_atoms and r["atom_name"] not in print_atoms:
            continue
        print(
            f"TOKEN row={r['token_row']} token_index={r['token_index']} "
            f"chain={r['chain_id']} asym_id={r['asym_id']} "
            f"resi={r['residue_index']} slot={r['atom_slot']} "
            f"atom={r['atom_name']} endpoint={r['is_extra_cov_endpoint']} "
            f"{r['endpoint_label']}"
        )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json_path", required=True)
    parser.add_argument("--out_csv", required=True)
    parser.add_argument("--out_json", required=True)
    parser.add_argument("--print_chain", default="")
    parser.add_argument(
        "--print_atoms",
        default="",
        help="Comma-separated atom names to print, e.g. N,CA,C,C9,C2,N2",
    )
    args = parser.parse_args()

    json_path = Path(args.json_path).resolve()
    if not json_path.is_file():
        raise FileNotFoundError(json_path)

    print("===== Load fold input =====")
    print("json_path =", json_path)

    fold_input = folding_input.Input.from_json(json_path.read_text(), json_path)

    print("name =", fold_input.name)
    print("chains =", [(c.id, len(c), type(c).__name__) for c in fold_input.chains])
    print("rng_seeds =", fold_input.rng_seeds)
    print("extra_covalent_atom_pairs =", fold_input.extra_covalent_atom_pairs)

    if len(fold_input.rng_seeds) > 1:
        fold_input = dataclasses.replace(
            fold_input,
            rng_seeds=(fold_input.rng_seeds[0],),
        )
        print("rng_seeds(feature-only) =", fold_input.rng_seeds)

    print("===== Build CCD =====")
    ccd = chemical_components.Ccd(user_ccd=fold_input.user_ccd)
    print("CCD OK")

    print("===== Call featurisation.featurise_input =====")
    # Different AF3/HF3/AF3-Staple branches use slightly different
    # featurise_input signatures. Build kwargs dynamically so this tool works
    # on clean AF3-Staple as well as older HF3-derived trees.
    featurise_sig = inspect.signature(featurisation.featurise_input)
    featurise_kwargs = {
        "fold_input": fold_input,
        "ccd": ccd,
        "buckets": None,
        "verbose": True,
        "conformer_max_iterations": None,
        "head_to_tail": False,
        "list_cid_ss": [],
    }
    featurise_kwargs = {
        k: v for k, v in featurise_kwargs.items()
        if k in featurise_sig.parameters
    }

    print("featurise_input accepted kwargs =", sorted(featurise_kwargs))

    batches = featurisation.featurise_input(**featurise_kwargs)

    print("num batches =", len(batches))
    if not batches:
        raise RuntimeError("featurise_input returned zero batches.")

    batch = batches[0]

    rows = make_rows(batch, fold_input)

    out_csv = Path(args.out_csv).resolve()
    out_json = Path(args.out_json).resolve()

    write_csv(rows, out_csv)
    write_summary(out_json, args, fold_input, batch, rows)

    print_atoms = {x.strip() for x in args.print_atoms.split(",") if x.strip()}
    print_selected(rows, args.print_chain, print_atoms)

    print("===== output =====")
    print("csv =", out_csv)
    print("json =", out_json)
    print("num_atom_rows =", len(rows))
    print("num_tokens =", int(np.asarray(batch["asym_id"]).shape[0]))

    endpoint_rows = [r for r in rows if r["is_extra_cov_endpoint"] == "YES"]
    print("num_extra_cov_endpoint_rows =", len(endpoint_rows))
    for r in endpoint_rows:
        print(
            f"ENDPOINT chain={r['chain_id']} resi={r['residue_index']} "
            f"atom={r['atom_name']} row={r['token_row']} slot={r['atom_slot']} "
            f"{r['endpoint_label']}"
        )


if __name__ == "__main__":
    main()
