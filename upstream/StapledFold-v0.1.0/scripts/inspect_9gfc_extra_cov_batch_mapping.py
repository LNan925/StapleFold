from __future__ import annotations

import argparse
import inspect
import json
from pathlib import Path

import numpy as np

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation


def load_ccd(user_ccd: str | None):
  if not hasattr(chemical_components, "cached_ccd"):
    raise RuntimeError("chemical_components.cached_ccd 不存在，请检查 AF3 版本。")

  fn = chemical_components.cached_ccd
  sig = inspect.signature(fn)
  print("cached_ccd 参数 =", sig)

  if "user_ccd" in sig.parameters:
    return fn(user_ccd=user_ccd)
  if "user_ccd_cif" in sig.parameters:
    return fn(user_ccd_cif=user_ccd)
  return fn()


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--json_path", required=True)
  parser.add_argument("--out_npz", required=True)
  args = parser.parse_args()

  json_path = Path(args.json_path)
  out_npz = Path(args.out_npz)
  out_npz.parent.mkdir(parents=True, exist_ok=True)

  print("读取 JSON =", json_path)
  fold_input = folding_input.Input.from_json(
      json_path.read_text(),
      json_path=json_path,
  )

  print("任务名 =", fold_input.name)
  print("随机种子 =", fold_input.rng_seeds)
  print("extra_covalent_atom_pairs =", fold_input.extra_covalent_atom_pairs)

  if not fold_input.extra_covalent_atom_pairs:
    raise RuntimeError("输入里没有 extra_covalent_atom_pairs。")

  for chain in fold_input.protein_chains:
    print("链", chain.id, "长度 =", len(chain), "CCD 序列 =", chain.to_ccd_sequence())
    print("  unpaired_msa 是否存在 =", chain.unpaired_msa is not None)
    print("  paired_msa 是否存在 =", chain.paired_msa is not None)
    print("  templates 数量 =", len(chain.templates or []))

  ccd = load_ccd(fold_input.user_ccd)

  print("开始构建 batch 特征。")
  batches = featurisation.featurise_input(
      fold_input=fold_input,
      ccd=ccd,
      buckets=None,
      verbose=True,
  )

  print("batch 数量 =", len(batches))
  batch = batches[0]

  print("batch keys 数量 =", len(batch))
  print("是否包含 extra_cov_token_pair_mask =", "extra_cov_token_pair_mask" in batch)
  print("是否包含 extra_cov_token_target_dist =", "extra_cov_token_target_dist" in batch)

  if "extra_cov_token_pair_mask" not in batch:
    raise RuntimeError("batch 缺少 extra_cov_token_pair_mask。")
  if "extra_cov_token_target_dist" not in batch:
    raise RuntimeError("batch 缺少 extra_cov_token_target_dist。")

  mask = np.asarray(batch["extra_cov_token_pair_mask"])
  dist = np.asarray(batch["extra_cov_token_target_dist"])

  print("mask shape =", mask.shape, "dtype =", mask.dtype)
  print("dist shape =", dist.shape, "dtype =", dist.dtype)

  nonzero = np.argwhere(mask > 0)
  print("mask nonzero =", nonzero.tolist())

  for row1, row2 in nonzero.tolist():
    print(
        f"pair [{row1}, {row2}] target_dist = "
        f"{float(dist[row1, row2]):.3f}"
    )

  if nonzero.shape[0] != 2:
    raise RuntimeError(f"期望双向两个非零位置，实际 {nonzero.shape[0]} 个。")

  vals = [float(dist[i, j]) for i, j in nonzero.tolist()]
  if not all(abs(v - 1.5) < 1e-5 for v in vals):
    raise RuntimeError(f"目标距离不是 1.5 Å: {vals}")

  np.savez_compressed(
      out_npz,
      extra_cov_token_pair_mask=mask,
      extra_cov_token_target_dist=dist,
      nonzero=nonzero,
  )
  print("保存检查结果 =", out_npz)
  print("9GFC_EXTRA_COV_BATCH_MAPPING_OK")


if __name__ == "__main__":
  main()
