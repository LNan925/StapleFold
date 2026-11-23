from __future__ import annotations

import os
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation
from alphafold3.model import feat_batch
from alphafold3.model.network import diffusion_head
from alphafold3.model.network import featurization


ROOT = Path("/data/LN_project/af3_staple_bondorder")

TESTDIR = ROOT / "work" / "bondorder_stage2a_mapping"
OUTDIR = ROOT / "results" / "bondorder_stage3b_network_boundary"
OUTDIR.mkdir(parents=True, exist_ok=True)

CASES = (
    ("legacy", TESTDIR / "legacy.json", -1),
    ("single", TESTDIR / "single.json", 1),
    ("double", TESTDIR / "double.json", 2),
)

EXPECTED_ROWS = [[90, 110], [110, 90]]
EXPECTED_DIST = 1.465


def key_path_to_text(path) -> str:
  parts = []

  for key in path:
    if hasattr(key, "name"):
      parts.append(str(key.name))
    elif hasattr(key, "key"):
      parts.append(str(key.key))
    elif hasattr(key, "idx"):
      parts.append(str(key.idx))
    else:
      parts.append(str(key))

  return ".".join(parts)


def check_case(
    label: str,
    json_path: Path,
    expected_order: int,
) -> None:

  print()
  print("=" * 72)
  print(f"CASE = {label}")
  print("=" * 72)

  # ========================================================
  # 1. Real AF3 input -> raw features -> feat_batch.Batch
  # ========================================================

  fold_input = folding_input.Input.from_json(
      json_path.read_text(),
      json_path=json_path,
  )

  ccd = chemical_components.Ccd(
      user_ccd=fold_input.user_ccd
  )

  batches = featurisation.featurise_input(
      fold_input=fold_input,
      ccd=ccd,
      buckets=None,
      verbose=False,
  )

  if len(batches) != 1:
    raise RuntimeError(
        f"{label}: expected 1 batch, got {len(batches)}"
    )

  raw_batch = batches[0]

  batch = feat_batch.Batch.from_data_dict(
      raw_batch
  )

  tf = batch.token_features

  mask = np.asarray(
      tf.extra_cov_token_pair_mask
  )
  dist = np.asarray(
      tf.extra_cov_token_target_dist
  )
  order = np.asarray(
      tf.extra_cov_token_bond_order
  )

  rows = np.argwhere(
      mask > 0
  ).tolist()

  print()
  print("===== NETWORK BOUNDARY INPUT =====")
  print("Batch type =", type(batch))
  print("TokenFeatures type =", type(tf))
  print("rows =", rows)
  print("bond-order dtype =", order.dtype)

  if rows != EXPECTED_ROWS:
    raise RuntimeError(
        f"{label}: rows {rows} != {EXPECTED_ROWS}"
    )

  for i, j in rows:
    print(
        f"BOUNDARY [{i}, {j}] "
        f"mask={int(mask[i,j])} "
        f"targetDist={float(dist[i,j]):.3f} "
        f"bondOrder={int(order[i,j])}"
    )

    if int(mask[i, j]) != 1:
      raise RuntimeError(
          f"{label}: mask[{i},{j}] != 1"
      )

    if abs(
        float(dist[i, j]) - EXPECTED_DIST
    ) >= 1e-5:
      raise RuntimeError(
          f"{label}: wrong target distance"
      )

    if int(order[i, j]) != expected_order:
      raise RuntimeError(
          f"{label}: bondOrder[{i},{j}] "
          f"{order[i,j]} != {expected_order}"
      )

  print("NETWORK_BOUNDARY_INPUT_PASS")

  # ========================================================
  # 2. Verify bondOrder is part of the real JAX PyTree
  #
  # This matters because model/diffusion code receives Batch
  # through JAX/Haiku transformations.
  # ========================================================

  print()
  print("===== JAX PYTREE VISIBILITY =====")

  path_leaves, treedef = (
      jax.tree_util.tree_flatten_with_path(batch)
  )

  matches = []

  for path, leaf in path_leaves:
    path_text = key_path_to_text(path)

    if "extra_cov_token_bond_order" in path_text:
      arr = np.asarray(leaf)
      matches.append(
          (path_text, arr)
      )

      print(
          "bondOrder PyTree path =",
          path_text,
      )
      print(
          "bondOrder PyTree shape =",
          arr.shape,
          "dtype =",
          arr.dtype,
      )

  print(
      "PyTree leaf count =",
      len(path_leaves),
  )
  print(
      "bondOrder PyTree matches =",
      len(matches),
  )

  if len(matches) != 1:
    raise RuntimeError(
        f"{label}: expected exactly one "
        "extra_cov_token_bond_order PyTree leaf, "
        f"got {len(matches)}"
    )

  pytree_path, pytree_order = matches[0]

  if not np.array_equal(
      order,
      pytree_order,
  ):
    raise RuntimeError(
        f"{label}: bondOrder changed in JAX PyTree"
    )

  print("JAX_PYTREE_BONDORDER_PASS")

  # ========================================================
  # 3. Real network featurization boundary:
  #    batch.token_features -> create_relative_encoding()
  # ========================================================

  print()
  print("===== NETWORK RELATIVE ENCODING =====")

  relative_encoding = (
      featurization.create_relative_encoding(
          seq_features=batch.token_features,
          max_relative_idx=32,
          max_relative_chain=2,
      )
  )

  relative_encoding_np = np.asarray(
      relative_encoding
  )

  print(
      "relative encoding shape =",
      relative_encoding_np.shape,
  )

  if relative_encoding_np.shape[0] != mask.shape[0]:
    raise RuntimeError(
        f"{label}: relative encoding token dimension mismatch"
    )

  if relative_encoding_np.shape[1] != mask.shape[1]:
    raise RuntimeError(
        f"{label}: relative encoding pair dimension mismatch"
    )

  # Verify the TokenFeatures object was not modified.
  order_after_relative = np.asarray(
      batch.token_features.extra_cov_token_bond_order
  )

  if not np.array_equal(
      order,
      order_after_relative,
  ):
    raise RuntimeError(
        f"{label}: bondOrder changed across "
        "create_relative_encoding()"
    )

  print("NETWORK_RELATIVE_ENCODING_PASS")

  # ========================================================
  # 4. Real network target-feature boundary
  # ========================================================

  print()
  print("===== NETWORK TARGET FEATURE =====")

  target_feat = featurization.create_target_feat(
      batch=batch,
      append_per_atom_features=False,
  )

  target_feat_np = np.asarray(
      target_feat
  )

  print(
      "target feature shape =",
      target_feat_np.shape,
  )

  if target_feat_np.shape[0] != mask.shape[0]:
    raise RuntimeError(
        f"{label}: target feature token dimension mismatch"
    )

  order_after_target = np.asarray(
      batch.token_features.extra_cov_token_bond_order
  )

  if not np.array_equal(
      order,
      order_after_target,
  ):
    raise RuntimeError(
        f"{label}: bondOrder changed across "
        "create_target_feat()"
    )

  print("NETWORK_TARGET_FEATURE_PASS")

  # ========================================================
  # 5. Actual V9.3B diffusion-guidance function boundary
  #
  # IMPORTANT:
  # Disable V9 guidance here.
  # We are testing only whether the real diffusion function
  # receives the feat_batch.Batch intact.
  #
  # Stage 3B must NOT change numerical guidance behaviour.
  # ========================================================

  print()
  print("===== V9.3B DIFFUSION BOUNDARY =====")

  previous_enable = os.environ.get(
      "AF3_HF3_V9_ENABLE"
  )
  previous_npz = os.environ.get(
      "AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ"
  )

  try:
    os.environ["AF3_HF3_V9_ENABLE"] = "0"
    os.environ[
        "AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ"
    ] = ""

    atom_mask = np.asarray(
        batch.predicted_structure_info.atom_mask
    )

    positions_np = np.zeros(
        atom_mask.shape + (3,),
        dtype=np.float32,
    )

    positions = jnp.asarray(
        positions_np
    )

    guided_positions = (
        diffusion_head.apply_v9_partial_fragment_projection_guidance(
            positions=positions,
            batch=batch,
            noise_level=jnp.asarray(
                1.0,
                dtype=jnp.float32,
            ),
            noise_level_max=jnp.asarray(
                1.0,
                dtype=jnp.float32,
            ),
        )
    )

    guided_np = np.asarray(
        guided_positions
    )

  finally:
    if previous_enable is None:
      os.environ.pop(
          "AF3_HF3_V9_ENABLE",
          None,
      )
    else:
      os.environ[
          "AF3_HF3_V9_ENABLE"
      ] = previous_enable

    if previous_npz is None:
      os.environ.pop(
          "AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ",
          None,
      )
    else:
      os.environ[
          "AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ"
      ] = previous_npz

  print(
      "synthetic positions shape =",
      positions_np.shape,
  )
  print(
      "diffusion output shape =",
      guided_np.shape,
  )

  if guided_np.shape != positions_np.shape:
    raise RuntimeError(
        f"{label}: diffusion boundary changed shape"
    )

  # Guidance is disabled, so the output must be unchanged.
  if not np.array_equal(
      guided_np,
      positions_np,
  ):
    raise RuntimeError(
        f"{label}: V9 guidance disabled but positions changed"
    )

  order_after_diffusion = np.asarray(
      batch.token_features.extra_cov_token_bond_order
  )

  if not np.array_equal(
      order,
      order_after_diffusion,
  ):
    raise RuntimeError(
        f"{label}: bondOrder changed across "
        "V9 diffusion boundary"
    )

  for i, j in rows:
    if int(
        order_after_diffusion[i, j]
    ) != expected_order:
      raise RuntimeError(
          f"{label}: bondOrder lost at "
          "diffusion boundary"
      )

  print(
      "DIFFUSION boundary bondOrder =",
      [
          int(order_after_diffusion[i, j])
          for i, j in rows
      ],
  )

  print("V93B_DIFFUSION_BOUNDARY_PASS")

  # ========================================================
  # 6. Save evidence
  # ========================================================

  outfile = OUTDIR / (
      f"{label}_stage3b_network_boundary.npz"
  )

  np.savez_compressed(
      outfile,
      pair_mask=mask,
      target_dist=dist,
      bond_order=order,
      rows=np.asarray(
          rows,
          dtype=np.int32,
      ),
      expected_order=np.asarray(
          expected_order,
          dtype=np.int32,
      ),
      relative_encoding_shape=np.asarray(
          relative_encoding_np.shape,
          dtype=np.int32,
      ),
      target_feature_shape=np.asarray(
          target_feat_np.shape,
          dtype=np.int32,
      ),
      diffusion_positions_shape=np.asarray(
          guided_np.shape,
          dtype=np.int32,
      ),
  )

  print("saved =", outfile)

  print()
  print(
      "STAGE3B_CASE_PASS "
      f"case={label} "
      f"bondOrder={expected_order} "
      f"rows={rows}"
  )


def main() -> None:

  print("=" * 72)
  print("STAGE 3B MODEL / NETWORK BOUNDARY TEST")
  print("=" * 72)

  print(
      "diffusion guidance function =",
      diffusion_head.apply_v9_partial_fragment_projection_guidance,
  )

  for label, json_path, expected_order in CASES:
    check_case(
        label=label,
        json_path=json_path,
        expected_order=expected_order,
    )

  print()
  print("=" * 72)
  print("STAGE3B_NETWORK_BOUNDARY_PASS")
  print("=" * 72)


if __name__ == "__main__":
  main()
