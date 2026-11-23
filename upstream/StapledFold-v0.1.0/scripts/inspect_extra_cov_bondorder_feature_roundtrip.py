from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation
from alphafold3.model import features as model_features


def main() -> None:
  parser = argparse.ArgumentParser()

  parser.add_argument("--json_path", required=True)
  parser.add_argument("--out_npz", required=True)
  parser.add_argument(
      "--expected_bond_order",
      required=True,
      type=int,
      choices=(-1, 1, 2),
  )

  args = parser.parse_args()

  json_path = Path(args.json_path)
  out_npz = Path(args.out_npz)
  expected_order = int(args.expected_bond_order)

  out_npz.parent.mkdir(parents=True, exist_ok=True)

  print("============================================")
  print("STAGE 2B FEATURE ROUND-TRIP TEST")
  print("============================================")
  print("JSON =", json_path)
  print("expected_bond_order =", expected_order)

  # ----------------------------------------------------------
  # 1. Parse folding input
  # ----------------------------------------------------------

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
    raise RuntimeError("没有 extra_covalent_atom_pairs")

  if len(fold_input.extra_covalent_atom_pairs) != 1:
    raise RuntimeError(
        "本测试要求恰好 1 个 extra covalent pair，"
        f"实际 {len(fold_input.extra_covalent_atom_pairs)}"
    )

  (
      atom1,
      atom2,
      target_distance,
      bond_type,
      parsed_order,
  ) = fold_input.extra_covalent_atom_pairs[0]

  expected_from_parser = (
      -1 if parsed_order is None else int(parsed_order)
  )

  print("atom1 =", atom1)
  print("atom2 =", atom2)
  print("target_distance =", target_distance)
  print("bond_type =", bond_type)
  print("parsed_order =", parsed_order)
  print("encoded parser order =", expected_from_parser)

  if expected_from_parser != expected_order:
    raise RuntimeError(
        "parser order 与测试期望不一致："
        f"{expected_from_parser} != {expected_order}"
    )

  # ----------------------------------------------------------
  # 2. Build real AF3 batch
  # ----------------------------------------------------------

  ccd = chemical_components.Ccd(
      user_ccd=fold_input.user_ccd
  )

  print()
  print("===== CCD =====")
  print("ORA =", "ORA" in ccd)
  print("ORB =", "ORB" in ccd)

  if "ORA" not in ccd or "ORB" not in ccd:
    raise RuntimeError("CCD 缺少 ORA / ORB")

  print()
  print("===== FEATURISATION =====")

  batches = featurisation.featurise_input(
      fold_input=fold_input,
      ccd=ccd,
      buckets=None,
      verbose=True,
  )

  if not batches:
    raise RuntimeError("featurisation 没有产生 batch")

  batch = batches[0]

  required = (
      "extra_cov_token_pair_mask",
      "extra_cov_token_target_dist",
      "extra_cov_token_bond_order",
  )

  for key in required:
    print(f"{key} exists =", key in batch)
    if key not in batch:
      raise RuntimeError(f"batch 缺少 {key}")

  direct_mask = np.asarray(
      batch["extra_cov_token_pair_mask"]
  )
  direct_dist = np.asarray(
      batch["extra_cov_token_target_dist"]
  )
  direct_order = np.asarray(
      batch["extra_cov_token_bond_order"]
  )

  print()
  print("===== DIRECT BATCH =====")
  print(
      "mask shape =",
      direct_mask.shape,
      "dtype =",
      direct_mask.dtype,
  )
  print(
      "dist shape =",
      direct_dist.shape,
      "dtype =",
      direct_dist.dtype,
  )
  print(
      "order shape =",
      direct_order.shape,
      "dtype =",
      direct_order.dtype,
  )

  if not (
      direct_mask.shape
      == direct_dist.shape
      == direct_order.shape
  ):
    raise RuntimeError(
        "三张矩阵 shape 不一致："
        f"mask={direct_mask.shape}, "
        f"dist={direct_dist.shape}, "
        f"order={direct_order.shape}"
    )

  direct_rows = np.argwhere(
      direct_mask > 0
  ).tolist()

  print("direct rows =", direct_rows)

  if len(direct_rows) != 2:
    raise RuntimeError(
        f"期望 2 个对称位置，实际 {direct_rows}"
    )

  for i, j in direct_rows:
    print(
        f"DIRECT [{i}, {j}] "
        f"mask={int(direct_mask[i, j])} "
        f"targetDist={float(direct_dist[i, j]):.3f} "
        f"bondOrder={int(direct_order[i, j])}"
    )

  # ----------------------------------------------------------
  # 3. TokenFeatures.from_data_dict()
  # ----------------------------------------------------------

  print()
  print("===== TokenFeatures.from_data_dict =====")

  token_features = (
      model_features.TokenFeatures.from_data_dict(batch)
  )

  feature_mask = np.asarray(
      token_features.extra_cov_token_pair_mask
  )
  feature_dist = np.asarray(
      token_features.extra_cov_token_target_dist
  )
  feature_order = np.asarray(
      token_features.extra_cov_token_bond_order
  )

  feature_rows = np.argwhere(
      feature_mask > 0
  ).tolist()

  print("feature rows =", feature_rows)

  for i, j in feature_rows:
    print(
        f"FEATURE [{i}, {j}] "
        f"mask={int(feature_mask[i, j])} "
        f"targetDist={float(feature_dist[i, j]):.3f} "
        f"bondOrder={int(feature_order[i, j])}"
    )

  # Complete matrix equality.
  if not np.array_equal(
      direct_mask,
      feature_mask,
  ):
    raise RuntimeError(
        "pair mask 在 TokenFeatures.from_data_dict 中发生变化"
    )

  if not np.array_equal(
      direct_dist,
      feature_dist,
  ):
    raise RuntimeError(
        "target distance 在 TokenFeatures.from_data_dict 中发生变化"
    )

  if not np.array_equal(
      direct_order,
      feature_order,
  ):
    raise RuntimeError(
        "bond order 在 TokenFeatures.from_data_dict 中发生变化"
    )

  print("FROM_DATA_DICT_MATRIX_EQUALITY_PASS")

  # ----------------------------------------------------------
  # 4. TokenFeatures.as_data_dict()
  # ----------------------------------------------------------

  print()
  print("===== TokenFeatures.as_data_dict =====")

  roundtrip = token_features.as_data_dict()

  for key in required:
    print(f"roundtrip {key} exists =", key in roundtrip)

    if key not in roundtrip:
      raise RuntimeError(
          f"as_data_dict() 丢失 {key}"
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

  if not np.array_equal(
      direct_mask,
      rt_mask,
  ):
    raise RuntimeError(
        "pair mask round-trip 后发生变化"
    )

  if not np.array_equal(
      direct_dist,
      rt_dist,
  ):
    raise RuntimeError(
        "target distance round-trip 后发生变化"
    )

  if not np.array_equal(
      direct_order,
      rt_order,
  ):
    raise RuntimeError(
        "bond order round-trip 后发生变化"
    )

  print("AS_DATA_DICT_MATRIX_EQUALITY_PASS")

  # ----------------------------------------------------------
  # 5. Chemical-pair semantic checks
  # ----------------------------------------------------------

  print()
  print("===== SEMANTIC CHECK =====")

  expected_dist = float(target_distance)

  for i, j in direct_rows:
    if int(rt_mask[i, j]) != 1:
      raise RuntimeError(
          f"[{i},{j}] pair mask != 1"
      )

    if abs(
        float(rt_dist[i, j])
        - expected_dist
    ) >= 1e-5:
      raise RuntimeError(
          f"[{i},{j}] target distance 错误："
          f"{rt_dist[i,j]} != {expected_dist}"
      )

    if int(rt_order[i, j]) != expected_order:
      raise RuntimeError(
          f"[{i},{j}] bond order 错误："
          f"{rt_order[i,j]} != {expected_order}"
      )

  # Matrix background must stay zero.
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
        "非 extra-covalent pair 的 bond order "
        f"背景出现非 0 值：{bad.tolist()}"
    )

  print("SEMANTIC_CHECK_PASS")

  # ----------------------------------------------------------
  # 6. Old-batch compatibility
  # ----------------------------------------------------------

  print()
  print("===== OLD BATCH FALLBACK CHECK =====")

  old_batch = dict(batch)
  old_batch.pop(
      "extra_cov_token_bond_order",
      None,
  )

  old_features = (
      model_features.TokenFeatures.from_data_dict(
          old_batch
      )
  )

  old_order = np.asarray(
      old_features.extra_cov_token_bond_order
  )

  print(
      "old-batch fallback unique bond-order values =",
      np.unique(old_order).tolist(),
  )

  if np.any(old_order != 0):
    raise RuntimeError(
        "历史 batch 缺少 bond-order feature 时，"
        "fallback 应该是全 0"
    )

  print("OLD_BATCH_FALLBACK_PASS")

  # ----------------------------------------------------------
  # 7. Save evidence
  # ----------------------------------------------------------

  np.savez_compressed(
      out_npz,
      direct_mask=direct_mask,
      direct_dist=direct_dist,
      direct_order=direct_order,
      feature_mask=feature_mask,
      feature_dist=feature_dist,
      feature_order=feature_order,
      roundtrip_mask=rt_mask,
      roundtrip_dist=rt_dist,
      roundtrip_order=rt_order,
      rows=np.asarray(
          direct_rows,
          dtype=np.int32,
      ),
      expected_bond_order=np.asarray(
          expected_order,
          dtype=np.int32,
      ),
      expected_target_distance=np.asarray(
          expected_dist,
          dtype=np.float32,
      ),
  )

  print()
  print("============================================")
  print(
      "FEATURE_ROUNDTRIP_PASS "
      f"bondOrder={expected_order} "
      f"rows={direct_rows} "
      f"targetDistance={expected_dist:.3f}"
  )
  print("saved =", out_npz)
  print("============================================")


if __name__ == "__main__":
  main()
