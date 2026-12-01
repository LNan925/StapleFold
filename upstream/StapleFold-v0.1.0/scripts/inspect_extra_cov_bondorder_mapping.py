from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation


def main() -> None:
  parser = argparse.ArgumentParser()

  parser.add_argument("--json_path", required=True)
  parser.add_argument("--out_npz", required=True)
  parser.add_argument(
      "--expected_bond_order",
      required=True,
      type=int,
      choices=(-1, 1, 2),
      help=(
          "-1 = legacy / unspecified, "
          "1 = single, "
          "2 = double"
      ),
  )

  args = parser.parse_args()

  json_path = Path(args.json_path)
  out_npz = Path(args.out_npz)
  expected_bond_order = int(args.expected_bond_order)

  out_npz.parent.mkdir(parents=True, exist_ok=True)

  print("========================================")
  print("BOND ORDER TOKEN MAPPING TEST")
  print("========================================")
  print("JSON =", json_path)
  print("expected_bond_order =", expected_bond_order)

  # ----------------------------------------------------------
  # Parse JSON
  # ----------------------------------------------------------

  fold_input = folding_input.Input.from_json(
      json_path.read_text(),
      json_path=json_path,
  )

  print("任务名 =", fold_input.name)
  print("随机种子 =", fold_input.rng_seeds)
  print(
      "extra_covalent_atom_pairs =",
      fold_input.extra_covalent_atom_pairs,
  )

  if not fold_input.extra_covalent_atom_pairs:
    raise RuntimeError(
        "输入里没有 extra_covalent_atom_pairs。"
    )

  if len(fold_input.extra_covalent_atom_pairs) != 1:
    raise RuntimeError(
        "本测试要求恰好一个 extra covalent pair，"
        f"实际 {len(fold_input.extra_covalent_atom_pairs)} 个。"
    )

  (
      atom1,
      atom2,
      target_distance,
      bond_type,
      parsed_bond_order,
  ) = fold_input.extra_covalent_atom_pairs[0]

  encoded_expected = (
      -1
      if parsed_bond_order is None
      else int(parsed_bond_order)
  )

  print()
  print("===== PARSED EXTRA COVALENT PAIR =====")
  print("atom1 =", atom1)
  print("atom2 =", atom2)
  print("target_distance =", target_distance)
  print("bond_type =", bond_type)
  print("parsed_bond_order =", parsed_bond_order)
  print("encoded_expected =", encoded_expected)

  if encoded_expected != expected_bond_order:
    raise RuntimeError(
        "JSON parser 得到的 bond order 与测试期望不一致："
        f"parsed={encoded_expected}, "
        f"expected={expected_bond_order}"
    )

  # ----------------------------------------------------------
  # CCD
  # ----------------------------------------------------------

  print()
  print("===== CCD =====")

  ccd = chemical_components.Ccd(
      user_ccd=fold_input.user_ccd
  )

  print("CCD 是否包含 ORA =", "ORA" in ccd)
  print("CCD 是否包含 ORB =", "ORB" in ccd)

  if "ORA" not in ccd or "ORB" not in ccd:
    raise RuntimeError(
        "CCD 中没有 ORA 或 ORB，请检查 userCCD。"
    )

  # ----------------------------------------------------------
  # Build actual batch features
  # ----------------------------------------------------------

  print()
  print("===== BUILD BATCH =====")

  batches = featurisation.featurise_input(
      fold_input=fold_input,
      ccd=ccd,
      buckets=None,
      verbose=True,
  )

  print("batch 数量 =", len(batches))

  if not batches:
    raise RuntimeError("没有生成 batch。")

  batch = batches[0]

  required_features = (
      "extra_cov_token_pair_mask",
      "extra_cov_token_target_dist",
      "extra_cov_token_bond_order",
  )

  print()
  print("===== FEATURE PRESENCE =====")

  for key in required_features:
    print(
        f"{key} exists =",
        key in batch,
    )

    if key not in batch:
      raise RuntimeError(
          f"batch 缺少 {key}。"
      )

  mask = np.asarray(
      batch["extra_cov_token_pair_mask"]
  )
  dist = np.asarray(
      batch["extra_cov_token_target_dist"]
  )
  order = np.asarray(
      batch["extra_cov_token_bond_order"]
  )

  print()
  print("===== FEATURE SHAPES =====")
  print("mask  shape =", mask.shape, "dtype =", mask.dtype)
  print("dist  shape =", dist.shape, "dtype =", dist.dtype)
  print("order shape =", order.shape, "dtype =", order.dtype)

  if mask.shape != dist.shape or mask.shape != order.shape:
    raise RuntimeError(
        "三张 extra covalent token 矩阵 shape 不一致："
        f"mask={mask.shape}, "
        f"dist={dist.shape}, "
        f"order={order.shape}"
    )

  # ----------------------------------------------------------
  # Locate actual covalent pair
  # ----------------------------------------------------------

  nonzero = np.argwhere(mask > 0)

  print()
  print("===== TOKEN MAPPING =====")
  print("mask nonzero =", nonzero.tolist())

  if nonzero.shape[0] != 2:
    raise RuntimeError(
        "期望对称的两个 pair-mask 非零位置，"
        f"实际 {nonzero.shape[0]} 个："
        f"{nonzero.tolist()}"
    )

  rows = nonzero.tolist()

  for row1, row2 in rows:
    print(
        f"pair [{row1}, {row2}] "
        f"mask={int(mask[row1, row2])} "
        f"targetDist={float(dist[row1, row2]):.3f} "
        f"bondOrder={int(order[row1, row2])}"
    )

  # ----------------------------------------------------------
  # Check symmetry
  # ----------------------------------------------------------

  row1, row2 = rows[0]

  if [row2, row1] not in rows:
    raise RuntimeError(
        "token pair 不对称："
        f"{rows}"
    )

  print()
  print("===== SYMMETRY CHECK =====")

  print(
      "mask symmetry =",
      mask[row1, row2],
      mask[row2, row1],
  )

  print(
      "dist symmetry =",
      dist[row1, row2],
      dist[row2, row1],
  )

  print(
      "bond order symmetry =",
      order[row1, row2],
      order[row2, row1],
  )

  if int(mask[row1, row2]) != 1:
    raise RuntimeError(
        "pair mask 正向不是 1。"
    )

  if int(mask[row2, row1]) != 1:
    raise RuntimeError(
        "pair mask 反向不是 1。"
    )

  # ----------------------------------------------------------
  # Check target distance
  # Use the JSON value, never hard-code 1.5 Å.
  # ----------------------------------------------------------

  expected_dist = float(target_distance)

  dist_values = [
      float(dist[i, j])
      for i, j in rows
  ]

  if not all(
      abs(v - expected_dist) < 1e-5
      for v in dist_values
  ):
    raise RuntimeError(
        "targetDistance mapping 错误："
        f"expected={expected_dist}, "
        f"actual={dist_values}"
    )

  # ----------------------------------------------------------
  # Check bond order
  # ----------------------------------------------------------

  order_values = [
      int(order[i, j])
      for i, j in rows
  ]

  if order_values != [
      expected_bond_order,
      expected_bond_order,
  ]:
    raise RuntimeError(
        "bondOrder mapping 错误："
        f"expected={expected_bond_order}, "
        f"actual={order_values}"
    )

  # Matrix background must remain 0.
  background = order[
      mask == 0
  ]

  if background.size and np.any(background != 0):
    bad = np.unique(background[background != 0])

    raise RuntimeError(
        "非 extra-covalent pair 的 bond-order "
        f"背景不是 0，发现 {bad.tolist()}"
    )

  # ----------------------------------------------------------
  # Save evidence
  # ----------------------------------------------------------

  np.savez_compressed(
      out_npz,
      extra_cov_token_pair_mask=mask,
      extra_cov_token_target_dist=dist,
      extra_cov_token_bond_order=order,
      nonzero=nonzero,
      expected_bond_order=np.asarray(
          expected_bond_order,
          dtype=np.int32,
      ),
      expected_target_distance=np.asarray(
          expected_dist,
          dtype=np.float32,
      ),
  )

  print()
  print("===== RESULT =====")
  print("保存检查结果 =", out_npz)

  print(
      "TOKEN_MAPPING_PASS "
      f"bondOrder={expected_bond_order} "
      f"rows={rows} "
      f"targetDistance={expected_dist:.3f}"
  )


if __name__ == "__main__":
  main()
