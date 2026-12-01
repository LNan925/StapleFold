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
  echo "PREPARING CORRECTED 6-SEED RUN: $NEW"
  echo "================================================================"

  if [[ ! -s "$MANIFEST" ]]; then
    echo "[ERROR] manifest missing: $MANIFEST"
    exit 2
  fi

  SOURCE_DATA_JSON=$(
    awk -F= \
      '$1=="DATA_JSON"{print substr($0,index($0,"=")+1)}' \
      "$MANIFEST"
  )

  ROOT_NPZ=$(
    awk -F= \
      '$1=="ROOT_NPZ"{print substr($0,index($0,"=")+1)}' \
      "$MANIFEST"
  )

  ORA_RESI=$(
    awk -F= '$1=="ORA_RESI"{print $2}' "$MANIFEST"
  )

  ORB_RESI=$(
    awk -F= '$1=="ORB_RESI"{print $2}' "$MANIFEST"
  )

  for file in \
    "$SOURCE_DATA_JSON" \
    "$ROOT_NPZ" \
    "$MODEL_DIR/af3.bin"
  do
    if [[ ! -s "$file" ]]; then
      echo "[ERROR] missing or empty: $file"
      exit 3
    fi
  done

  INPUT_DIR="$AF3_ROOT/inputs/$NEW"

  DATA_JSON_6="$INPUT_DIR/${BASE,,}_smiles_v3_6seeds_HIEfix_v1_data.json"

  mkdir -p "$INPUT_DIR"

  # ------------------------------------------------------------
  # 从已经修复并重新处理的 seed1 data JSON 创建六种子版本。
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


source_path = Path(sys.argv[1])
output_path = Path(sys.argv[2])
base = sys.argv[3]
ora_resi = int(sys.argv[4])
orb_resi = int(sys.argv[5])

expected_sequences = {
    "9GF9": "KETAAAXFEXQHMDS",
    "9GFE": "AHXILHXLLA",
    "9GFI": "HKILXRLLX",
}

expected_sequence = expected_sequences[base]

obj = json.loads(source_path.read_text())


def protein_id(protein):
    value = protein.get("id")

    if isinstance(value, list) and len(value) == 1:
        return value[0]

    return value


b_chain = None

for item in obj.get("sequences", []):
    protein = item.get("protein")

    if protein and protein_id(protein) == "B":
        b_chain = protein
        break

if b_chain is None:
    raise RuntimeError(f"{base}: B chain not found")

actual_sequence = b_chain.get("sequence")

if actual_sequence != expected_sequence:
    raise RuntimeError(
        f"{base}: incorrect B sequence before six-seed run: "
        f"{actual_sequence!r} != {expected_sequence!r}"
    )

expected_modifications = [
    {"ptmType": "ORA", "ptmPosition": ora_resi},
    {"ptmType": "ORB", "ptmPosition": orb_resi},
]

if b_chain.get("modifications") != expected_modifications:
    raise RuntimeError(
        f"{base}: modification mismatch: "
        f"{b_chain.get('modifications')!r} "
        f"!= {expected_modifications!r}"
    )

pairs = obj.get("extraCovalentAtomPairs", [])

if len(pairs) != 1:
    raise RuntimeError(
        f"{base}: expected one extra covalent pair, "
        f"found {len(pairs)}"
    )

pair = pairs[0]

expected_pair = {
    "chainId1": "B",
    "residueIndex1": ora_resi,
    "atomName1": "C1",
    "chainId2": "B",
    "residueIndex2": orb_resi,
    "atomName2": "N4",
}

for key, expected_value in expected_pair.items():
    actual_value = pair.get(key)

    if actual_value != expected_value:
        raise RuntimeError(
            f"{base}: pair mismatch for {key}: "
            f"{actual_value!r} != {expected_value!r}"
        )

ccd = obj.get("userCCD", "")
normalized_ccd = " ".join(ccd.split())

ccd_checks = {
    "C6-N4 DOUB": (
        "ORB C6 N4 DOUB" in normalized_ccd
        or "ORB N4 C6 DOUB" in normalized_ccd
    ),
    "C6-N3 SING": (
        "ORB C6 N3 SING" in normalized_ccd
        or "ORB N3 C6 SING" in normalized_ccd
    ),
    "C6-N2 SING": (
        "ORB C6 N2 SING" in normalized_ccd
        or "ORB N2 C6 SING" in normalized_ccd
    ),
}

failed = [
    label
    for label, passed in ccd_checks.items()
    if not passed
]

if failed:
    raise RuntimeError(
        f"{base}: userCCD checks failed: {failed}"
    )

obj["name"] = f"{base.lower()}_smiles_v3_6seeds_HIEfix_v1"
obj["modelSeeds"] = [1, 2, 3, 4, 5, 6]

output_path.write_text(
    json.dumps(obj, indent=2) + "\n"
)

print("source_data_json =", source_path)
print("output_json =", output_path)
print("name =", obj["name"])
print("modelSeeds =", obj["modelSeeds"])
print("B_sequence =", actual_sequence)
print("modifications =", b_chain.get("modifications"))
print("extraCovalentAtomPairs =", pairs)
print("userCCD_checks =", ccd_checks)
PY

  test -s "$DATA_JSON_6"

  # ------------------------------------------------------------
  # 设置新的 HIEfix 六种子结果路径。
  # ------------------------------------------------------------
  OUT="$AF3_ROOT/outputs/$NEW/infer_6seeds_STRICT_V93B_root_weighted_r6_b400_step100_HIEfix_v1"

  LOG="$AF3_ROOT/logs/$NEW/05_infer_6seeds_STRICT_V93B_root_weighted_r6_b400_step100_HIEfix_v1.log"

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

  JOB_DIR="$OUT/${BASE,,}_smiles_v3_6seeds_HIEfix_v1"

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

  echo "[OK] finished $NEW"
  echo "sample_count=$SAMPLE_COUNT"
  echo "model_cif_count=$MODEL_CIF_COUNT"

  if [[ "$SAMPLE_COUNT" -ne 30 ]]; then
    echo "[ERROR] expected 30 samples, got $SAMPLE_COUNT"
    exit 4
  fi

  if [[ "$MODEL_CIF_COUNT" -ne 31 ]]; then
    echo "[WARN] expected 31 model CIF files, got $MODEL_CIF_COUNT"
  fi
done

echo
echo "[OK] all three corrected V3 six-seed inferences completed"
