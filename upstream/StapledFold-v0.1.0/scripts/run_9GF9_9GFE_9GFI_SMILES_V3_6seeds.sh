#!/usr/bin/env bash
set -euo pipefail

STAP_ROOT="/data/LN_project/stapep_template"
AF3_ROOT="/data/LN_project/af3_staple"
AF3_CODE="$AF3_ROOT/src/alphafold3"

AF3_PY="/data/miniconda3/envs/af3_staple/bin/python"

DB_DIR="/data/alphafold3_data/public_databases"
MODEL_DIR="/home/login/Documents/pycharmprojects/zhr/alphafold3/models"

export PYTHONPATH="$AF3_CODE/src:${PYTHONPATH:-}"

STAMP=$(date +%Y%m%d_%H%M%S)

cd "$AF3_CODE"

for BASE in 9GF9 9GFE 9GFI; do
  NEW="${BASE}_SMILES_V3"

  MANIFEST="$STAP_ROOT/structure/$NEW/09_reports/${NEW}_af3_seed1_prepare_manifest.txt"

  echo
  echo "================================================================"
  echo "PREPARING 6-SEED INFERENCE: $NEW"
  echo "================================================================"

  if [[ ! -s "$MANIFEST" ]]; then
    echo "[ERROR] manifest missing: $MANIFEST"
    exit 2
  fi

  ORA_RESI=$(
    awk -F= '$1=="ORA_RESI"{print $2}' "$MANIFEST"
  )

  ORB_RESI=$(
    awk -F= '$1=="ORB_RESI"{print $2}' "$MANIFEST"
  )

  SOURCE_DATA_JSON=$(
    awk -F= '$1=="DATA_JSON"{print substr($0,index($0,"=")+1)}' \
      "$MANIFEST"
  )

  ROOT_NPZ=$(
    awk -F= '$1=="ROOT_NPZ"{print substr($0,index($0,"=")+1)}' \
      "$MANIFEST"
  )

  CANONICAL_USERCCD=$(
    awk -F= '$1=="CANONICAL_USERCCD"{print substr($0,index($0,"=")+1)}' \
      "$MANIFEST"
  )

  for f in \
    "$SOURCE_DATA_JSON" \
    "$ROOT_NPZ" \
    "$CANONICAL_USERCCD" \
    "$MODEL_DIR/af3.bin"
  do
    if [[ ! -s "$f" ]]; then
      echo "[ERROR] missing or empty: $f"
      exit 3
    fi
  done

  INPUT_DIR="$AF3_ROOT/inputs/$NEW"
  DATA_JSON_6="$INPUT_DIR/${BASE,,}_smiles_v3_6seeds_reuse_A_msa_data.json"

  mkdir -p "$INPUT_DIR"

  # ------------------------------------------------------------
  # 1. 从已处理的 seed1 data JSON 创建六种子版本
  # ------------------------------------------------------------
  "$AF3_PY" - \
    "$SOURCE_DATA_JSON" \
    "$DATA_JSON_6" \
    "$BASE" \
    "$ORA_RESI" \
    "$ORB_RESI" <<'PY'
from __future__ import annotations

import json
import sys
from pathlib import Path

src = Path(sys.argv[1])
dst = Path(sys.argv[2])
base = sys.argv[3]
ora_resi = int(sys.argv[4])
orb_resi = int(sys.argv[5])

obj = json.loads(src.read_text())

obj["name"] = f"{base.lower()}_smiles_v3_6seeds_reuse_A_msa"
obj["modelSeeds"] = [1, 2, 3, 4, 5, 6]

pairs = obj.get("extraCovalentAtomPairs", [])

if len(pairs) != 1:
    raise RuntimeError(
        f"Expected one extra covalent pair, found {len(pairs)}"
    )

pair = pairs[0]

expected = {
    "chainId1": "B",
    "residueIndex1": ora_resi,
    "atomName1": "C1",
    "chainId2": "B",
    "residueIndex2": orb_resi,
    "atomName2": "N4",
}

for key, value in expected.items():
    if pair.get(key) != value:
        raise RuntimeError(
            f"Extra covalent pair mismatch for {key}: "
            f"actual={pair.get(key)!r}, expected={value!r}"
        )

ccd = obj.get("userCCD", "")

checks = {
    "ORB C6-N4 DOUB": (
        "ORB C6 N4 DOUB" in ccd
        or "ORB N4 C6 DOUB" in ccd
    ),
    "ORB C6-N3 SING": (
        "ORB C6 N3 SING" in ccd
        or "ORB N3 C6 SING" in ccd
    ),
    "ORB C6-N2 SING": (
        "ORB C6 N2 SING" in ccd
        or "ORB N2 C6 SING" in ccd
    ),
}

failed = [
    label for label, passed in checks.items()
    if not passed
]

if failed:
    raise RuntimeError(
        f"userCCD bond-order checks failed: {failed}"
    )

dst.write_text(json.dumps(obj, indent=2) + "\n")

print("wrote =", dst)
print("name =", obj["name"])
print("modelSeeds =", obj["modelSeeds"])
print("extraCovalentAtomPairs =", pairs)
print("userCCD_checks =", checks)
PY

  # ------------------------------------------------------------
  # 2. 审计 NPZ 端点
  # ------------------------------------------------------------
  "$AF3_PY" - \
    "$ROOT_NPZ" \
    "$ORA_RESI" \
    "$ORB_RESI" <<'PY'
from __future__ import annotations

import ast
import sys

import numpy as np

path = sys.argv[1]
ora_resi = int(sys.argv[2])
orb_resi = int(sys.argv[3])

z = np.load(path, allow_pickle=True)


def normalize_endpoint(value):
    array = np.asarray(value)

    if array.ndim == 0:
        obj = array.item()
    else:
        obj = array.tolist()

    if isinstance(obj, bytes):
        obj = obj.decode("utf-8")

    if isinstance(obj, str):
        obj = ast.literal_eval(obj)

    if not isinstance(obj, (list, tuple)) or len(obj) != 3:
        raise RuntimeError(
            f"Cannot parse endpoint: {obj!r}"
        )

    return str(obj[0]), int(obj[1]), str(obj[2])


endpoint1 = normalize_endpoint(z["endpoint1"])
endpoint2 = normalize_endpoint(z["endpoint2"])

expected1 = ("B", ora_resi, "C1")
expected2 = ("B", orb_resi, "N4")

print("NPZ =", path)
print("endpoint1 =", endpoint1)
print("endpoint2 =", endpoint2)
print("target_dist =", z["target_dist"])
print("anchor_count =", len(z["anchor_rows"]))
print("target_count =", len(z["target_rows"]))

if endpoint1 != expected1:
    raise RuntimeError(
        f"endpoint1 mismatch: {endpoint1} != {expected1}"
    )

if endpoint2 != expected2:
    raise RuntimeError(
        f"endpoint2 mismatch: {endpoint2} != {expected2}"
    )

if len(z["target_rows"]) != 12:
    raise RuntimeError(
        f"Unexpected target count: {len(z['target_rows'])}"
    )
PY

  # ------------------------------------------------------------
  # 3. 设置本 case 输出路径
  # ------------------------------------------------------------
  OUT="$AF3_ROOT/outputs/$NEW/infer_6seeds_STRICT_V93B_root_weighted_r6_b400_step100_v1"

  LOG="$AF3_ROOT/logs/$NEW/03_infer_6seeds_STRICT_V93B_root_weighted_r6_b400_step100_v1.log"

  if [[ -d "$OUT" ]] && \
     find "$OUT" -mindepth 1 -maxdepth 1 | grep -q .; then

    mv "$OUT" "${OUT}.backup_${STAMP}"
    echo "[BACKUP] ${OUT}.backup_${STAMP}"
  fi

  if [[ -s "$LOG" ]]; then
    mv "$LOG" "${LOG}.backup_${STAMP}"
  fi

  mkdir -p "$OUT" "$(dirname "$LOG")"

  echo
  echo "================================================================"
  echo "RUNNING $NEW"
  echo "JSON=$DATA_JSON_6"
  echo "NPZ=$ROOT_NPZ"
  echo "OUT=$OUT"
  echo "LOG=$LOG"
  echo "================================================================"

  # ------------------------------------------------------------
  # 4. 六种子推理
  # ------------------------------------------------------------
  env \
    CUDA_VISIBLE_DEVICES=0 \
    XLA_PYTHON_CLIENT_PREALLOCATE=false \
    XLA_PYTHON_CLIENT_MEM_FRACTION=0.80 \
    AF3_HF3_EXTRA_COV_ENABLE=0 \
    AF3_HF3_V9_ENABLE=1 \
    AF3_HF3_V9_LOCAL_FRAME=0 \
    AF3_HF3_V9_GROUP_CROSSLINK_ENABLE=0 \
    AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ="$ROOT_NPZ" \
    AF3_HF3_V9_SCHEDULE=late_window \
    AF3_HF3_V9_LATE_WINDOW_START=0.40 \
    AF3_HF3_V9_BETA_MIN=0.000 \
    AF3_HF3_V9_BETA_MAX=0.400 \
    AF3_HF3_V9_BETA_POWER=1.0 \
    AF3_HF3_V9_MAX_STEP=1.00 \
    AF3_HF3_V10_TOPOLOGY_ENABLE=0 \
    AF3_HF3_V11_ENABLE=0 \
    "$AF3_PY" run_alphafold.py \
      --json_path="$DATA_JSON_6" \
      --db_dir="$DB_DIR" \
      --model_dir="$MODEL_DIR" \
      --output_dir="$OUT" \
      --norun_data_pipeline \
      > "$LOG" 2>&1

  echo "[OK] finished $NEW"

  # ------------------------------------------------------------
  # 5. 运行结束后即时统计
  # ------------------------------------------------------------
  JOB_DIR="$OUT/${BASE,,}_smiles_v3_6seeds_reuse_A_msa"

  SAMPLE_COUNT=$(
    find "$JOB_DIR" \
      -mindepth 1 \
      -maxdepth 1 \
      -type d \
      -name 'seed-*_sample-*' \
      | wc -l
  )

  MODEL_CIF_COUNT=$(
    find "$JOB_DIR" \
      -type f \
      -name '*_model.cif' \
      | wc -l
  )

  echo "sample_count=$SAMPLE_COUNT"
  echo "model_cif_count=$MODEL_CIF_COUNT"

  if [[ "$SAMPLE_COUNT" -ne 30 ]]; then
    echo "[ERROR] $NEW expected 30 samples, got $SAMPLE_COUNT"
    exit 5
  fi

  # 30 个 sample + 1 个顶层最佳模型副本。
  if [[ "$MODEL_CIF_COUNT" -ne 31 ]]; then
    echo "[WARN] $NEW expected 31 model CIF files, got $MODEL_CIF_COUNT"
  fi
done

echo
echo "[OK] all three V3 six-seed inferences completed"
