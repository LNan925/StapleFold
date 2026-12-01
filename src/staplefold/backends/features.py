"""Campaign-independent V9.3B guidance generation using actual AF3 atom slots."""
from __future__ import annotations

import copy
from pathlib import Path

from staplefold.io import chain_ids, read_json, require, sha256, write_json


def reconcile_reference_atoms(lookup, reference, residue_count):
    """Match reference heavy atoms, allowing only an unpredicted terminal OXT.

    Receptor atoms are outside this check. The returned reference is independent
    of the input, which remains the complete provenance record.
    """
    cid = reference["guidance_chain"]
    reference_atoms = {(cid, a["resi"], a["name"]) for a in reference["atoms"] if a["element"] not in ("H", "D")}
    actual_atoms = {k for k in lookup if k[0] == cid}
    missing = reference_atoms - actual_atoms
    require(all(k[1] == residue_count and k[2] == "OXT" for k in missing), f"Unmapped reference atoms: {sorted(missing)}")
    require(not actual_atoms - reference_atoms, "Unexpected peptide feature atoms")
    guidance_ref = copy.deepcopy(reference)
    guidance_ref["atoms"] = [a for a in guidance_ref["atoms"] if (cid, a["resi"], a["name"]) in actual_atoms]
    return guidance_ref, sorted(missing)


def make_payload(lookup, reference, bucket, options):
    import numpy as np
    cid = reference["guidance_chain"]
    xyz = {(cid, a["resi"], a["name"]): np.asarray(a["xyz"], np.float32) for a in reference["atoms"] if a["element"] not in ("H", "D")}
    roots = [e["position"] for e in reference["case"]["endpoints"]]
    endpoints = [(cid, e["position"], e["atom"]) for e in reference["case"]["endpoints"]]
    actual = {k for k in lookup if k[0] == cid}
    require(actual == set(xyz), f"Peptide atom mismatch; missing={sorted(set(xyz)-actual)}, extra={sorted(actual-set(xyz))}")
    anchors = [(cid, r, a) for r in range(min(roots), max(roots)+1) for a in ("N", "CA", "C")]
    weighted = [k for k in anchors for _ in range(options["root_repeat"] if k[1] in roots else options["middle_repeat"])]
    targets = [k for k in xyz if k[1] in roots and k[2] not in ("N", "CA", "C", "O", "OXT")]
    require(bool(targets) and all(k in targets for k in endpoints), "No side-chain targets or missing endpoint target")
    require(all(k in lookup for k in weighted + targets), "Unmapped guidance atom")
    require(all(0 <= row < bucket and slot >= 0 for row, slot in lookup.values()), "Invalid guidance atom index")
    def idx(keys, col):
        return np.asarray([lookup[k][col] for k in keys], np.int32)
    payload = {
        "v9_version": np.asarray("V9.3B_root_weighted_r" + str(options["root_repeat"]) + "_" + reference["case"]["id"]),
        "anchor_rows": idx(weighted, 0), "anchor_slots": idx(weighted, 1),
        "template_anchor_pos": np.asarray([xyz[k] for k in weighted], np.float32),
        "target_rows": idx(targets, 0), "target_slots": idx(targets, 1),
        "template_target_pos": np.asarray([xyz[k] for k in targets], np.float32),
        "target_weights": np.asarray([options["endpoint_weight"] if k in endpoints else 1.0 for k in targets], np.float32),
        "target_group": np.asarray([0 if k[1] == roots[0] else 1 for k in targets], np.int32),
        "num_tokens": np.asarray(bucket, np.int32), "root_residues": np.asarray(roots, np.int32),
        "root_repeat": np.asarray(options["root_repeat"], np.int32), "middle_repeat": np.asarray(options["middle_repeat"], np.int32),
    }
    return payload


def generate(input_path, reference_path, output, config):
    import numpy as np
    from alphafold3.common import folding_input
    from alphafold3.constants import chemical_components
    from alphafold3.data import featurisation
    from alphafold3.model import feat_batch
    from alphafold3.model.network import diffusion_head
    from . import token_mapping

    input_path, reference_path, output = Path(input_path), Path(reference_path), Path(output)
    output.mkdir(parents=True, exist_ok=False)
    raw, ref = read_json(input_path), read_json(reference_path)
    cid = config["peptide"]["chain_id"]
    require(ref["guidance_chain"] == cid, "Reference guidance chain mismatch")
    fi = folding_input.Input.from_json(input_path.read_text(encoding="utf-8"), input_path)
    require(list(fi.rng_seeds) == config["af3"]["seeds"], "AF3 seed list changed")
    require([c.id for c in fi.chains] == chain_ids(raw["sequences"]), "Parser changed chain order")
    guided = next((c for c in fi.chains if c.id == cid), None)
    require(guided is not None and list(guided.to_ccd_sequence()) == ref["names"], "Parser changed guided-peptide chemistry")
    parsed = read_json_text(fi.to_json())
    require(parsed.get("extraCovalentAtomPairs") == raw["extraCovalentAtomPairs"], "Parser changed extra covalent records")
    require(raw["bondedAtomPairs"] == ref["bondedAtomPairs"], "Reference bond list mismatch")
    (output / "parser_roundtrip.json").write_text(fi.to_json(), encoding="utf-8")
    ccd = chemical_components.Ccd(user_ccd=fi.user_ccd)
    # Do not silently replace missing receptor MSA with query-only sequences.
    for chain in fi.chains:
        if isinstance(chain, folding_input.ProteinChain):
            require(chain.unpaired_msa is not None and chain.paired_msa is not None and chain.templates is not None,
                    f"Chain {chain.id} needs processed MSA/templates; enable runtime.data_pipeline or supply a processed context_input")
    batches = featurisation.featurise_input(fold_input=fi, ccd=ccd, buckets=tuple(config["af3"]["buckets"]), verbose=True)
    require(len(batches) == len(fi.rng_seeds), "Feature batch count differs from seeds")
    lookup0, selected_bucket, checks = None, None, []
    for seed, batch in zip(fi.rng_seeds, batches, strict=True):
        rows = token_mapping.make_rows(batch, fi)
        lookup = {(r["chain_id"], int(r["residue_index"]), r["atom_name"]): (int(r["token_row"]), int(r["atom_slot"])) for r in rows}
        require(len(lookup) == len(rows), "Ambiguous AF3 atom mapping")
        require({k[0] for k in lookup} == {c.id for c in fi.chains}, "Feature chain set differs from input")
        if lookup0 is None:
            lookup0 = lookup
            token_mapping.write_csv(rows, output / "token_atoms.csv")
        else:
            require(lookup == lookup0, "Atom mapping differs across seeds")
        fb = feat_batch.Batch.from_data_dict(batch)
        mask = np.asarray(fb.predicted_structure_info.atom_mask)
        bucket = int(mask.shape[0])
        if selected_bucket is None:
            selected_bucket = bucket
        require(bucket == selected_bucket and all(mask[r, s] > 0 for r, s in lookup.values()), "Invalid predicted-atom mask or changing bucket")
        expected_pairs, expected_orders = set(), {}
        for pair in raw["extraCovalentAtomPairs"]:
            a = (pair["chainId1"], pair["residueIndex1"], pair["atomName1"])
            b = (pair["chainId2"], pair["residueIndex2"], pair["atomName2"])
            require(a in lookup and b in lookup, "Extra-covalent endpoint missing from features")
            i, j = lookup[a][0], lookup[b][0]
            require(i != j, "Extra covalent endpoints occupy the same token")
            for key in ((i, j), (j, i)):
                require(key not in expected_orders or expected_orders[key] == pair["bondOrder"], "Conflicting bond orders for a token pair")
                expected_pairs.add(key)
                expected_orders[key] = pair["bondOrder"]
        pairmask = np.asarray(fb.token_features.extra_cov_token_pair_mask)
        orders = np.asarray(fb.token_features.extra_cov_token_bond_order)
        require({tuple(x) for x in np.argwhere(pairmask > 0).tolist()} == expected_pairs, "Extra covalent token mask differs from input")
        require(all(orders[i, j] == order for (i, j), order in expected_orders.items()), "Extra covalent bond-order metadata differs from input")
        checks.append({"seed": int(seed), "atom_count": len(lookup), "bucket": bucket})
    guidance_ref, missing = reconcile_reference_atoms(lookup0, ref, len(config["peptide"]["residue_names"]))
    payload = make_payload(lookup0, guidance_ref, selected_bucket, config["guidance"])
    npz = output / "guidance.npz"
    np.savez_compressed(npz, **payload)
    with np.load(npz, allow_pickle=False) as saved:
        require(set(saved.files) == set(payload) and all(np.array_equal(saved[k], v) for k, v in payload.items()), "Guidance serialization changed arrays")
    summary = {"status": "STAPLEFOLD_FEATURES_PASS", "guidance_chain": cid, "chain_ids": [c.id for c in fi.chains], "seeds": checks, "selected_bucket": selected_bucket, "input_sha256": sha256(input_path), "reference_sha256": sha256(reference_path), "npz_sha256": sha256(npz), "anchor_count": len(payload["anchor_rows"]), "target_count": len(payload["target_rows"]), "predicted_geometry_screening": False, "guidance_enabled": config["guidance"].get("enabled", True), "unpredicted_terminal_atoms": sorted(missing)}
    summary["runtime_sources"] = {name: {"path": module.__file__, "sha256": sha256(module.__file__)} for name, module in (("folding_input", folding_input), ("diffusion_head", diffusion_head))}
    write_json(output / "feature_summary.json", summary)
    return summary


def read_json_text(text):
    import json
    return json.loads(text)
