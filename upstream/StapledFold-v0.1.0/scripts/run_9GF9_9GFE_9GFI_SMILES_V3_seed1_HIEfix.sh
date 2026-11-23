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
  echo "CHECKING $NEW"
  echo "================================================================"

  if [[ ! -s "$MANIFEST" ]]; then
    echo "[ERROR] manifest missing: $MANIFEST"
    exit 2
  fi

  DATA_JSON=$(
    awk -F= \
      '$1=="DATA_JSON"{print substr($0,index($0,"=")+1)}' \
      "$MANIFEST"
  )

  ROOT_NPZ=$(
    awk -F= \
      '$1=="ROOT_NPZ"{print substr($0,index($0,"=")+1)}' \
      "$MANIFEST"
  )

  if [[ ! -s "$DATA_JSON" ]]; then
    echo "[ERROR] processed data JSON missing: $DATA_JSON"
    exit 3
  fi

  if [[ ! -s "$ROOT_NPZ" ]]; then
    echo "[ERROR] fragment NPZ missing: $ROOT_NPZ"
    exit 3
  fi

  # ------------------------------------------------------------
  # 推理前再次确认修复后的 B 链序列和 seed。
  # ------------------------------------------------------------
  "$AF3_PY" - "$DATA_JSON" "$BASE" <<'PY'
import json
import sys

path = sys.argv[1]
base = sys.argv[2]

expected = {
    "9GF9": "KETAAAXFEXQHMDS",
    "9GFE": "AHXILHXLLA",
    "9GFI": "HKILXRLLX",
}[base]

obj = json.load(open(path))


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
    raise RuntimeError("B chain missing")

actual = b_chain.get("sequence")
seeds = obj.get("modelSeeds")

print("data_json =", path)
print("expected_B =", expected)
print("actual_B   =", actual)
print("modelSeeds =", seeds)
print("modifications =", b_chain.get("modifications"))
print("extraCovalentAtomPairs =", obj.get("extraCovalentAtomPairs"))

if actual != expected:
    raise RuntimeError(
        f"Incorrect B sequence: {actual!r} != {expected!r}"
    )

if seeds != [1]:
    raise RuntimeError(
        f"Expected seed1 data JSON, found modelSeeds={seeds!r}"
    )
PY

  OUT="$AF3_ROOT/outputs/$NEW/infer_seed1_STRICT_V93B_root_weighted_r6_b400_step100_HIEfix_v1"

  LOG="$AF3_ROOT/logs/$NEW/04_infer_seed1_STRICT_V93B_root_weighted_r6_b400_step100_HIEfix_v1.log"

  if [[ -d "$OUT" ]] && \
     find "$OUT" -mindepth 1 -maxdepth 1 | grep -q .; then
    mv "$OUT" "${OUT}.backup_${STAMP}"
  fi

  if [[ -s "$LOG" ]]; then
    mv "$LOG" "${LOG}.backup_${STAMP}"
  fi

  mkdir -p "$OUT" "$(dirname "$LOG")"

  echo
  echo "================================================================"
  echo "RUNNING $NEW"
  echo "DATA_JSON=$DATA_JSON"
  echo "ROOT_NPZ=$ROOT_NPZ"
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
      --json_path="$DATA_JSON" \
      --db_dir="$DB_DIR" \
      --model_dir="$MODEL_DIR" \
      --output_dir="$OUT" \
      --norun_data_pipeline \
      > "$LOG" 2>&1

  SAMPLE_COUNT=$(
    find "$OUT" \
      -type d \
      -name 'seed-1_sample-*' \
      | wc -l
  )

  MODEL_COUNT=$(
    find "$OUT" \
      -type f \
      -name '*_model.cif' \
      | wc -l
  )

  echo "[OK] finished $NEW"
  echo "sample_count=$SAMPLE_COUNT"
  echo "model_cif_count=$MODEL_COUNT"

  if [[ "$SAMPLE_COUNT" -ne 5 ]]; then
    echo "[ERROR] expected 5 samples, got $SAMPLE_COUNT"
    exit 4
  fi
done

echo
echo "[OK] all three corrected V3 seed1 inferences completed"
