from __future__ import annotations

from pathlib import Path

import numpy as np

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation
from alphafold3.model import feat_batch


ROOT = Path("/data/LN_project/af3_staple_bondorder")

TESTDIR = ROOT / "work" / "bondorder_stage2a_mapping"
OUTDIR = ROOT / "results" / "bondorder_stage3a_feat_batch"
OUTDIR.mkdir(parents=True, exist_ok=True)

CASES = (
    ("legacy", TESTDIR / "legacy.json", -1),
    ("single", TESTDIR / "single.json", 1),
    ("double", TESTDIR / "double.json", 2),
)

EXPECTED_ROWS = [[90, 110], [110, 90]]
EXPECTED_DIST = 1.465


def check_case(
    label: str,
    json_path: Path,
    expected_order: int,
) -> list[list[int]]:

  print()
  print("=" * 70)
  print(f"CASE = {label}")
  print("=" * 70)
  print("JSON =", json_path)
  print("expected bondOrder =", expected_order)

  # --------------------------------------------------------
  # 1. JSON -> folding_input
  # --------------------------------------------------------

  fold_input = folding_input.Input.from_json(
      json_path.read_text(),
      json_path=json_path,
  )

  print()
  print("===== FOLD INPUT =====")
  print("name =", fold_input.name)
  print(
      "extra_covalent_atom_pairs =",
      fold_input.extra_covalent_atom_pairs,
  )

  if not fold_input.extra_covalent_atom_pairs:
    raise RuntimeError(
        f"{label}: missing extra_covalent_atom_pairs"
    )

  if len(fold_input.extra_covalent_atom_pairs) != 1:
    raise RuntimeError(
        f"{label}: expected exactly one extra covalent pair"
    )

  (
      atom1,
      atom2,
      target_distance,
      bond_type,
      parsed_order,
  ) = fold_input.extra_covalent_atom_pairs[0]

  encoded_order = (
      -1
      if parsed_order is None
      else int(parsed_order)
  )

  print("atom1 =", atom1)
  print("atom2 =", atom2)
  print("target_distance =", target_distance)
  print("bond_type =", bond_type)
  print("parsed_order =", parsed_order)
  print("encoded_order =", encoded_order)

  if encoded_order != expected_order:
    raise RuntimeError(
        f"{label}: parser order "
        f"{encoded_order} != {expected_order}"
    )

  # --------------------------------------------------------
  # 2. Real AF3 featurisation
  # --------------------------------------------------------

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
        f"{label}: expected one batch, got {len(batches)}"
    )

  raw_batch = batches[0]

  print()
  print("===== RAW FEATURISATION BATCH =====")

  required = (
      "extra_cov_token_pair_mask",
      "extra_cov_token_target_dist",
      "extra_cov_token_bond_order",
  )

  for key in required:
    print(key, "exists =", key in raw_batch)

    if key not in raw_batch:
      raise RuntimeError(
          f"{label}: raw batch missing {key}"
      )

  raw_mask = np.asarray(
      raw_batch["extra_cov_token_pair_mask"]
  )
  raw_dist = np.asarray(
      raw_batch["extra_cov_token_target_dist"]
  )
  raw_order = np.asarray(
      raw_batch["extra_cov_token_bond_order"]
  )

  raw_rows = np.argwhere(
      raw_mask > 0
  ).tolist()

  print("raw rows =", raw_rows)

  for i, j in raw_rows:
    print(
        f"RAW [{i}, {j}] "
        f"mask={int(raw_mask[i, j])} "
        f"targetDist={float(raw_dist[i, j]):.3f} "
        f"bondOrder={int(raw_order[i, j])}"
    )

  if raw_rows != EXPECTED_ROWS:
    raise RuntimeError(
        f"{label}: unexpected raw rows "
        f"{raw_rows} != {EXPECTED_ROWS}"
    )

  # --------------------------------------------------------
  # 3. Real top-level AF3 feat_batch.Batch
  # --------------------------------------------------------

  print()
  print("===== feat_batch.Batch.from_data_dict =====")

  batch_obj = feat_batch.Batch.from_data_dict(
      raw_batch
  )

  print("Batch class =", type(batch_obj))
  print(
      "Batch module =",
      type(batch_obj).__module__,
  )
  print(
      "has token_features =",
      hasattr(batch_obj, "token_features"),
  )

  if not hasattr(batch_obj, "token_features"):
    raise RuntimeError(
        f"{label}: Batch object missing token_features"
    )

  tf = batch_obj.token_features

  obj_mask = np.asarray(
      tf.extra_cov_token_pair_mask
  )
  obj_dist = np.asarray(
      tf.extra_cov_token_target_dist
  )
  obj_order = np.asarray(
      tf.extra_cov_token_bond_order
  )

  obj_rows = np.argwhere(
      obj_mask > 0
  ).tolist()

  print("Batch.token_features rows =", obj_rows)

  for i, j in obj_rows:
    print(
        f"BATCH_OBJECT [{i}, {j}] "
        f"mask={int(obj_mask[i, j])} "
        f"targetDist={float(obj_dist[i, j]):.3f} "
        f"bondOrder={int(obj_order[i, j])}"
    )

  if not np.array_equal(raw_mask, obj_mask):
    raise RuntimeError(
        f"{label}: pair mask changed in feat_batch.Batch"
    )

  if not np.array_equal(raw_dist, obj_dist):
    raise RuntimeError(
        f"{label}: target distance changed in feat_batch.Batch"
    )

  if not np.array_equal(raw_order, obj_order):
    raise RuntimeError(
        f"{label}: bond order changed in feat_batch.Batch"
    )

  print("BATCH_OBJECT_MATRIX_EQUALITY_PASS")

  # --------------------------------------------------------
  # 4. Batch.as_data_dict()
  # --------------------------------------------------------

  print()
  print("===== feat_batch.Batch.as_data_dict =====")

  roundtrip = batch_obj.as_data_dict()

  for key in required:
    print(
        f"roundtrip {key} exists =",
        key in roundtrip,
    )

    if key not in roundtrip:
      raise RuntimeError(
          f"{label}: Batch.as_data_dict lost {key}"
      )

  rt_mask = np.asarray(
      roundtrip["extra_cov_token_pair_mask"]
  )
  rt_dist = np.asarray(
      roundtrip["extra_cov_token_target_dist"]
  )
  rt_order = np.asarray(
      roundtrip["extra_cov_token_bond_order"]
  )

  rt_rows = np.argwhere(
      rt_mask > 0
  ).tolist()

  print("roundtrip rows =", rt_rows)

  for i, j in rt_rows:
    print(
        f"ROUNDTRIP [{i}, {j}] "
        f"mask={int(rt_mask[i, j])} "
        f"targetDist={float(rt_dist[i, j]):.3f} "
        f"bondOrder={int(rt_order[i, j])}"
    )

  if not np.array_equal(raw_mask, rt_mask):
    raise RuntimeError(
        f"{label}: pair mask changed after Batch roundtrip"
    )

  if not np.array_equal(raw_dist, rt_dist):
    raise RuntimeError(
        f"{label}: target distance changed after Batch roundtrip"
    )

  if not np.array_equal(raw_order, rt_order):
    raise RuntimeError(
        f"{label}: bond order changed after Batch roundtrip"
    )

  print("BATCH_ROUNDTRIP_MATRIX_EQUALITY_PASS")

  # --------------------------------------------------------
  # 5. Semantic verification
  # --------------------------------------------------------

  print()
  print("===== SEMANTIC CHECK =====")

  if rt_rows != EXPECTED_ROWS:
    raise RuntimeError(
        f"{label}: final rows mismatch: {rt_rows}"
    )

  for i, j in rt_rows:

    if int(rt_mask[i, j]) != 1:
      raise RuntimeError(
          f"{label}: mask[{i},{j}] != 1"
      )

    if abs(
        float(rt_dist[i, j]) - EXPECTED_DIST
    ) >= 1e-5:
      raise RuntimeError(
          f"{label}: targetDist[{i},{j}] "
          f"{rt_dist[i,j]} != {EXPECTED_DIST}"
      )

    if int(rt_order[i, j]) != expected_order:
      raise RuntimeError(
          f"{label}: bondOrder[{i},{j}] "
          f"{rt_order[i,j]} != {expected_order}"
      )

  # All non-extra-covalent matrix positions stay 0.
  background_order = rt_order[
      rt_mask == 0
  ]

  if (
      background_order.size
      and np.any(background_order != 0)
  ):
    bad = np.unique(
        background_order[
            background_order != 0
        ]
    )

    raise RuntimeError(
        f"{label}: background bond-order values "
        f"are not zero: {bad.tolist()}"
    )

  print("SEMANTIC_CHECK_PASS")

  # --------------------------------------------------------
  # 6. Save evidence
  # --------------------------------------------------------

  outfile = OUTDIR / (
      f"{label}_stage3a_feat_batch.npz"
  )

  np.savez_compressed(
      outfile,
      raw_mask=raw_mask,
      raw_dist=raw_dist,
      raw_order=raw_order,
      batch_object_mask=obj_mask,
      batch_object_dist=obj_dist,
      batch_object_order=obj_order,
      roundtrip_mask=rt_mask,
      roundtrip_dist=rt_dist,
      roundtrip_order=rt_order,
      rows=np.asarray(
          rt_rows,
          dtype=np.int32,
      ),
      expected_order=np.asarray(
          expected_order,
          dtype=np.int32,
      ),
      expected_dist=np.asarray(
          EXPECTED_DIST,
          dtype=np.float32,
      ),
  )

  print("saved =", outfile)

  print()
  print(
      "STAGE3A_CASE_PASS "
      f"case={label} "
      f"bondOrder={expected_order} "
      f"rows={rt_rows} "
      f"targetDistance={EXPECTED_DIST:.3f}"
  )

  return rt_rows


def main() -> None:

  print("==============================================")
  print("STAGE 3A REAL feat_batch.Batch PROPAGATION")
  print("==============================================")

  print(
      "feat_batch.Batch =",
      feat_batch.Batch,
  )
  print(
      "feat_batch.Batch module =",
      feat_batch.Batch.__module__,
  )

  all_rows = []

  for label, json_path, expected_order in CASES:
    rows = check_case(
        label,
        json_path,
        expected_order,
    )
    all_rows.append(rows)

  # All three cases must map to identical token rows.
  if not all(
      rows == all_rows[0]
      for rows in all_rows
  ):
    raise RuntimeError(
        "legacy/single/double mapped to different token rows: "
        f"{all_rows}"
    )

  print()
  print("=" * 70)
  print("ALL THREE CASES USE IDENTICAL TOKEN ROWS")
  print("rows =", all_rows[0])

  print()
  print("STAGE3A_FEAT_BATCH_PROPAGATION_PASS")
  print("=" * 70)


if __name__ == "__main__":
  main()
