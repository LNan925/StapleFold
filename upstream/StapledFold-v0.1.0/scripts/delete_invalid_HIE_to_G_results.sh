#!/usr/bin/env bash
set -euo pipefail

AF3_ROOT="/data/LN_project/af3_staple"
BASELINE_ROOT="/data/LN_project/af3_official_baseline_v3"

targets=()

for CASE in \
  9GF9_SMILES_V3 \
  9GFE_SMILES_V3 \
  9GFI_SMILES_V3
do
  # 错误的 AF3-Staple seed1 和六种子结果。
  targets+=(
    "$AF3_ROOT/outputs/$CASE/infer_seed1_STRICT_V93B_root_weighted_r6_b400_step100_v1"
    "$AF3_ROOT/outputs/$CASE/infer_6seeds_STRICT_V93B_root_weighted_r6_b400_step100_v1"
    "$AF3_ROOT/logs/$CASE/02_infer_seed1_STRICT_V93B_root_weighted_r6_b400_step100_v1.log"
    "$AF3_ROOT/logs/$CASE/03_infer_6seeds_STRICT_V93B_root_weighted_r6_b400_step100_v1.log"

    # 错误的官方 AF3 baseline 输入、输出和日志。
    "$BASELINE_ROOT/inputs/${CASE}_official_baseline_6seeds.json"
    "$BASELINE_ROOT/outputs/$CASE/official_userCCD_template_bondedAtomPairs_6seeds_v1"
    "$BASELINE_ROOT/logs/$CASE/02_official_userCCD_template_bondedAtomPairs_6seeds_v1.log"
  )
done

# 三例错误任务的混合总日志。
targets+=(
  "$AF3_ROOT/logs/V3_three_cases_seed1_master.log"
  "$AF3_ROOT/logs/V3_three_cases_6seeds_master.log"
  "$BASELINE_ROOT/logs/official_af3_9gf_v3_4cases_6seeds_master.log"
  "$BASELINE_ROOT/reports/official_baseline_input_manifest.csv"
)

echo "===== deletion preview ====="

existing_count=0

for path in "${targets[@]}"; do
  # 防止变量为空或路径意外指向根目录。
  if [[ -z "$path" || "$path" == "/" ]]; then
    echo "[FATAL] unsafe path: '$path'"
    exit 10
  fi

  case "$path" in
    "$AF3_ROOT"/*|"$BASELINE_ROOT"/*)
      ;;
    *)
      echo "[FATAL] path outside allowed roots: $path"
      exit 11
      ;;
  esac

  # 绝不能误删修复后的结果。
  if [[ "$path" == *HIEfix* ]]; then
    echo "[FATAL] refusing to delete HIEfix path: $path"
    exit 12
  fi

  # 绝不能删除 9GFC。
  if [[ "$path" == *9GFC_SMILES_V3* ]]; then
    echo "[FATAL] refusing to delete 9GFC path: $path"
    exit 13
  fi

  if [[ -e "$path" || -L "$path" ]]; then
    echo "[DELETE] $path"
    existing_count=$((existing_count + 1))
  else
    echo "[ABSENT] $path"
  fi
done

echo
echo "existing_target_count=$existing_count"

for path in "${targets[@]}"; do
  if [[ -d "$path" && ! -L "$path" ]]; then
    rm -rf -- "$path"
  elif [[ -e "$path" || -L "$path" ]]; then
    rm -f -- "$path"
  fi
done

echo
echo "===== post-delete verification ====="

remaining=0

for path in "${targets[@]}"; do
  if [[ -e "$path" || -L "$path" ]]; then
    echo "[REMAINS] $path"
    remaining=$((remaining + 1))
  fi
done

if [[ "$remaining" -ne 0 ]]; then
  echo "[ERROR] remaining target count=$remaining"
  exit 20
fi

echo "[OK] all invalid HIE-to-G prediction results were deleted"
