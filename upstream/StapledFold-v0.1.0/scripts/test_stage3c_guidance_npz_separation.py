from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import jax.numpy as jnp
import numpy as np

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation
from alphafold3.model import feat_batch
from alphafold3.model.network import diffusion_head


ROOT = Path("/data/LN_project/af3_staple_bondorder")

TESTDIR = ROOT / "work" / "bondorder_stage2a_mapping"

OUTDIR = (
    ROOT
    / "results"
    / "bondorder_stage3c_guidance_npz"
)
OUTDIR.mkdir(
    parents=True,
    exist_ok=True,
)

BASE_NPZ = Path(
    "/data/LN_project/stapep_template/"
    "structure/9GFC/12_fragment_guidance/"
    "9GFC_v93b_B4_B8_root_weighted_r6_"
    "fragment_guidance_targets.npz"
)

CASES = (
    ("legacy", TESTDIR / "legacy.json", -1),
    ("single", TESTDIR / "single.json", 1),
    ("double", TESTDIR / "double.json", 2),
)

EXPECTED_ROWS = [
    [90, 110],
    [110, 90],
]

EXPECTED_DISTANCE = 1.465


def sha256(path: Path) -> str:
  h = hashlib.sha256()

  with path.open("rb") as f:
    while True:
      chunk = f.read(1024 * 1024)

      if not chunk:
        break

      h.update(chunk)

  return h.hexdigest()


def build_batch(
    json_path: Path,
) -> feat_batch.Batch:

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
        f"Expected one batch, got {len(batches)}"
    )

  return feat_batch.Batch.from_data_dict(
      batches[0]
  )


def main() -> None:

  print("=" * 72)
  print("STAGE 3C GUIDANCE / NPZ SEPARATION TEST")
  print("=" * 72)

  if not BASE_NPZ.is_file():
    raise RuntimeError(
        f"Missing base guidance NPZ: {BASE_NPZ}"
    )

  # ========================================================
  # 1. Audit production guidance NPZ
  # ========================================================

  print()
  print("===== BASE GUIDANCE NPZ =====")
  print("path =", BASE_NPZ)
  print("sha256 =", sha256(BASE_NPZ))

  with np.load(
      BASE_NPZ,
      allow_pickle=True,
  ) as z:

    npz_keys = list(z.files)

    print("keys =", npz_keys)

    required = (
        "anchor_rows",
        "anchor_slots",
        "template_anchor_pos",
        "target_rows",
        "target_slots",
        "template_target_pos",
        "target_weights",
    )

    for key in required:
      print(key, "exists =", key in z.files)

      if key not in z.files:
        raise RuntimeError(
            f"Base NPZ missing required key {key}"
        )

    if "bond_order" in z.files:
      raise RuntimeError(
          "Historical V9 NPZ unexpectedly contains bond_order"
      )

    if "extra_cov_token_bond_order" in z.files:
      raise RuntimeError(
          "Historical V9 NPZ unexpectedly contains "
          "extra_cov_token_bond_order"
      )

    anchor_rows = np.asarray(
        z["anchor_rows"]
    )
    anchor_slots = np.asarray(
        z["anchor_slots"]
    )
    target_rows = np.asarray(
        z["target_rows"]
    )
    target_slots = np.asarray(
        z["target_slots"]
    )

    print(
        "anchor_rows shape =",
        anchor_rows.shape,
    )
    print(
        "target_rows shape =",
        target_rows.shape,
    )

    if "num_tokens" in z.files:
      print(
          "NPZ num_tokens =",
          int(
              np.asarray(
                  z["num_tokens"]
              ).reshape(())
          ),
      )

    if "target_dist" in z.files:
      print(
          "NPZ target_dist =",
          float(
              np.asarray(
                  z["target_dist"]
              ).reshape(())
          ),
      )

    if "bond_type" in z.files:
      print(
          "NPZ bond_type =",
          np.asarray(z["bond_type"]),
      )

  print(
      "GUIDANCE_NPZ_GEOMETRY_ONLY_PASS"
  )

  # ========================================================
  # 2. Build the three real AF3 batches
  # ========================================================

  batches = {}

  for label, json_path, expected_order in CASES:

    print()
    print("-" * 72)
    print("BUILD CASE =", label)
    print("-" * 72)

    batch = build_batch(
        json_path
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

    print("rows =", rows)

    if rows != EXPECTED_ROWS:
      raise RuntimeError(
          f"{label}: rows mismatch: {rows}"
      )

    for i, j in rows:

      print(
          f"[{i}, {j}] "
          f"mask={int(mask[i,j])} "
          f"targetDist={float(dist[i,j]):.3f} "
          f"bondOrder={int(order[i,j])}"
      )

      if int(mask[i, j]) != 1:
        raise RuntimeError(
            f"{label}: pair mask incorrect"
        )

      if abs(
          float(dist[i, j])
          - EXPECTED_DISTANCE
      ) >= 1e-5:
        raise RuntimeError(
            f"{label}: target distance incorrect"
        )

      if int(
          order[i, j]
      ) != expected_order:
        raise RuntimeError(
            f"{label}: bond order incorrect"
        )

    batches[label] = batch

  print()
  print(
      "ALL_BATCH_BONDORDER_METADATA_PASS"
  )

  # ========================================================
  # 3. Verify production NPZ indexing fits this batch
  # ========================================================

  reference_batch = batches["double"]

  atom_mask = np.asarray(
      reference_batch
      .predicted_structure_info
      .atom_mask
  )

  num_tokens = atom_mask.shape[0]
  max_atoms = atom_mask.shape[1]

  print()
  print("===== NPZ / BATCH INDEX COMPATIBILITY =====")
  print("batch num_tokens =", num_tokens)
  print("batch max_atoms =", max_atoms)

  print(
      "max anchor row =",
      int(anchor_rows.max()),
  )
  print(
      "max target row =",
      int(target_rows.max()),
  )
  print(
      "max anchor slot =",
      int(anchor_slots.max()),
  )
  print(
      "max target slot =",
      int(target_slots.max()),
  )

  if int(anchor_rows.max()) >= num_tokens:
    raise RuntimeError(
        "anchor row exceeds batch token dimension"
    )

  if int(target_rows.max()) >= num_tokens:
    raise RuntimeError(
        "target row exceeds batch token dimension"
    )

  if int(anchor_slots.max()) >= max_atoms:
    raise RuntimeError(
        "anchor slot exceeds atom-slot dimension"
    )

  if int(target_slots.max()) >= max_atoms:
    raise RuntimeError(
        "target slot exceeds atom-slot dimension"
    )

  print(
      "NPZ_BATCH_INDEX_COMPATIBILITY_PASS"
  )

  # ========================================================
  # 4. Fixed deterministic synthetic positions
  # ========================================================

  rng = np.random.default_rng(
      20260920
  )

  positions_np = rng.normal(
      loc=0.0,
      scale=1.0,
      size=(
          num_tokens,
          max_atoms,
          3,
      ),
  ).astype(np.float32)

  positions = jnp.asarray(
      positions_np
  )

  # 0.20 is inside the historical late-window guidance
  # region when noise_level_max = 1.0 and start = 0.40.
  noise_level = jnp.asarray(
      0.20,
      dtype=jnp.float32,
  )

  noise_level_max = jnp.asarray(
      1.00,
      dtype=jnp.float32,
  )

  # ========================================================
  # 5. Historical successful V9.3B settings
  # ========================================================

  env_updates = {
      "AF3_HF3_V9_ENABLE": "1",
      "AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ": str(
          BASE_NPZ
      ),
      "AF3_HF3_V9_SCHEDULE": "late_window",
      "AF3_HF3_V9_LATE_WINDOW_START": "0.40",
      "AF3_HF3_V9_BETA_MAX": "0.400",
      "AF3_HF3_V9_MAX_STEP": "1.00",
      "AF3_HF3_V9_LOCAL_FRAME": "0",
      "AF3_HF3_V9_GROUP_CROSSLINK_ENABLE": "0",
      "AF3_HF3_V10_TOPOLOGY_ENABLE": "0",
      "AF3_HF3_V11_ENABLE": "0",
  }

  previous_env = {
      key: os.environ.get(key)
      for key in env_updates
  }

  outputs = {}

  try:

    for key, value in env_updates.items():
      os.environ[key] = value

    print()
    print("===== V9.3B GUIDANCE ACTIVE TEST =====")

    for label, _, expected_order in CASES:

      batch = batches[label]

      guided = (
          diffusion_head
          .apply_v9_partial_fragment_projection_guidance(
              positions=positions,
              batch=batch,
              noise_level=noise_level,
              noise_level_max=noise_level_max,
          )
      )

      guided_np = np.asarray(
          guided
      )

      delta = guided_np - positions_np

      max_abs_delta = float(
          np.max(
              np.abs(delta)
          )
      )

      rms_delta = float(
          np.sqrt(
              np.mean(
                  delta * delta
              )
          )
      )

      order = np.asarray(
          batch
          .token_features
          .extra_cov_token_bond_order
      )

      rows = np.argwhere(
          np.asarray(
              batch
              .token_features
              .extra_cov_token_pair_mask
          )
          > 0
      ).tolist()

      pair_orders = [
          int(order[i, j])
          for i, j in rows
      ]

      print()
      print("case =", label)
      print(
          "bondOrder at diffusion =",
          pair_orders,
      )
      print(
          "max_abs_guidance_delta =",
          max_abs_delta,
      )
      print(
          "rms_guidance_delta =",
          rms_delta,
      )

      if pair_orders != [
          expected_order,
          expected_order,
      ]:
        raise RuntimeError(
            f"{label}: bondOrder changed "
            "before guidance"
        )

      if not np.all(
          np.isfinite(
              guided_np
          )
      ):
        raise RuntimeError(
            f"{label}: guidance produced "
            "non-finite values"
        )

      # Guidance must actually be active.
      if max_abs_delta <= 1e-8:
        raise RuntimeError(
            f"{label}: V9 guidance appears inactive"
        )

      outputs[label] = guided_np

      print(
          "GUIDANCE_ACTIVE_PASS "
          f"case={label}"
      )

  finally:

    for key, old_value in previous_env.items():

      if old_value is None:
        os.environ.pop(
            key,
            None,
        )

      else:
        os.environ[key] = old_value

  # ========================================================
  # 6. Numerical invariance:
  #    only bondOrder differs between the three batches.
  #    V9.3B currently must ignore it.
  # ========================================================

  print()
  print("===== BOND ORDER NUMERICAL INVARIANCE =====")

  legacy = outputs["legacy"]
  single = outputs["single"]
  double = outputs["double"]

  def compare(
      name_a: str,
      a: np.ndarray,
      name_b: str,
      b: np.ndarray,
  ) -> None:

    max_diff = float(
        np.max(
            np.abs(a - b)
        )
    )

    print(
        f"{name_a} vs {name_b} "
        f"max_abs_diff = {max_diff}"
    )

    if not np.allclose(
        a,
        b,
        rtol=0.0,
        atol=1e-7,
    ):
      raise RuntimeError(
          f"V9 output changed with bondOrder: "
          f"{name_a} vs {name_b}"
      )

  compare(
      "legacy",
      legacy,
      "single",
      single,
  )

  compare(
      "legacy",
      legacy,
      "double",
      double,
  )

  compare(
      "single",
      single,
      "double",
      double,
  )

  print(
      "BONDORDER_NUMERICAL_INVARIANCE_PASS"
  )

  # ========================================================
  # 7. Save evidence
  # ========================================================

  evidence_npz = (
      OUTDIR
      / "stage3c_guidance_invariance.npz"
  )

  np.savez_compressed(
      evidence_npz,
      input_positions=positions_np,
      guided_legacy=legacy,
      guided_single=single,
      guided_double=double,
      expected_rows=np.asarray(
          EXPECTED_ROWS,
          dtype=np.int32,
      ),
      bond_orders=np.asarray(
          [-1, 1, 2],
          dtype=np.int32,
      ),
  )

  decision = {
      "stage": "3C",
      "status": "PASS",
      "bond_order_source_of_truth": (
          "batch.token_features."
          "extra_cov_token_bond_order"
      ),
      "guidance_npz_role": (
          "V9.3B geometry guidance only"
      ),
      "guidance_npz_modified": False,
      "guidance_npz_bond_order_added": False,
      "reason": (
          "bondOrder already reaches the diffusion "
          "boundary through feat_batch.Batch. "
          "Duplicating it into the V9.3B NPZ would "
          "create two sources of truth. "
          "Current V9.3B numerical behaviour is "
          "intentionally independent of bondOrder."
      ),
      "legacy_encoding": -1,
      "single_encoding": 1,
      "double_encoding": 2,
      "background_encoding": 0,
      "base_guidance_npz": str(
          BASE_NPZ
      ),
      "base_guidance_npz_sha256": sha256(
          BASE_NPZ
      ),
      "evidence_npz": str(
          evidence_npz
      ),
  }

  decision_json = (
      OUTDIR
      / "stage3c_architecture_decision.json"
  )

  decision_json.write_text(
      json.dumps(
          decision,
          indent=2,
      )
      + "\n"
  )

  print()
  print("evidence_npz =", evidence_npz)
  print("decision_json =", decision_json)

  print()
  print("=" * 72)
  print("STAGE3C_GUIDANCE_NPZ_SEPARATION_PASS")
  print("=" * 72)


if __name__ == "__main__":
  main()
