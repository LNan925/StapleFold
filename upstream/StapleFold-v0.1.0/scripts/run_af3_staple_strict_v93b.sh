#!/usr/bin/env bash
set -euo pipefail

CASE="${1:?Usage: run_af3_staple_strict_v93b.sh CASE JSON_PATH NPZ_PATH OUTPUT_DIR}"
JSON_PATH="${2:?Usage: run_af3_staple_strict_v93b.sh CASE JSON_PATH NPZ_PATH OUTPUT_DIR}"
NPZ_PATH="${3:?Usage: run_af3_staple_strict_v93b.sh CASE JSON_PATH NPZ_PATH OUTPUT_DIR}"
OUTPUT_DIR="${4:?Usage: run_af3_staple_strict_v93b.sh CASE JSON_PATH NPZ_PATH OUTPUT_DIR}"

AF3_ROOT="/data/LN_project/af3_staple"
AF3_CODE="$AF3_ROOT/src/alphafold3"
AF3_PY="/data/miniconda3/envs/af3_staple/bin/python"

DB_DIR="/data/alphafold3_data/public_databases"
MODEL_DIR="/home/login/Documents/pycharmprojects/zhr/alphafold3/models"

AF3_BIN="/data/miniconda3/envs/af3_staple/bin"

export PYTHONPATH="$AF3_CODE/src:${PYTHONPATH:-}"
export PATH="$AF3_BIN:${PATH:-}"

export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION="${XLA_PYTHON_CLIENT_MEM_FRACTION:-0.85}"

# ===== AF3-Staple strict V9.3B root-weighted-r6 setting =====
# 关闭 endpoint distance guidance；只使用 V9 fragment projection guidance。
export AF3_HF3_EXTRA_COV_ENABLE=0

export AF3_HF3_V9_ENABLE=1
export AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ="$NPZ_PATH"

# 不使用后来证明不稳定的 local-frame 和 group correction。
export AF3_HF3_V9_LOCAL_FRAME=0
export AF3_HF3_V9_GROUP_CROSSLINK_ENABLE=0

# 使用 9GFC 成功路线的 late-window 强模板片段引导。
export AF3_HF3_V9_SCHEDULE=late_window
export AF3_HF3_V9_LATE_WINDOW_START=0.40
export AF3_HF3_V9_BETA_MAX=0.400
export AF3_HF3_V9_BETA_MIN=0.000
export AF3_HF3_V9_BETA_POWER=1.0
export AF3_HF3_V9_MAX_STEP=1.00

# 显式关闭其他旧实验路线；如果代码里没有这些变量，也不会有副作用。
export AF3_HF3_V10_TOPOLOGY_ENABLE=0
export AF3_HF3_V11_ENABLE=0

echo "===== AF3-Staple strict V9.3B run ====="
echo "CASE=$CASE"
echo "JSON_PATH=$JSON_PATH"
echo "NPZ_PATH=$NPZ_PATH"
echo "OUTPUT_DIR=$OUTPUT_DIR"
echo "AF3_ROOT=$AF3_ROOT"
echo "AF3_CODE=$AF3_CODE"
echo "AF3_PY=$AF3_PY"
echo "DB_DIR=$DB_DIR"
echo "MODEL_DIR=$MODEL_DIR"
echo
echo "===== guidance env ====="
env | grep -E "AF3_HF3_EXTRA_COV|AF3_HF3_V9|AF3_HF3_V10|AF3_HF3_V11" | sort
echo

test -f "$JSON_PATH"
test -f "$NPZ_PATH"
test -f "$AF3_CODE/run_alphafold.py"
test -x "$AF3_PY"
test -d "$DB_DIR"
test -d "$MODEL_DIR"

mkdir -p "$OUTPUT_DIR"

"$AF3_PY" "$AF3_CODE/run_alphafold.py" \
  --jackhmmer_binary_path "$AF3_BIN/jackhmmer" \
  --hmmsearch_binary_path "$AF3_BIN/hmmsearch" \
  --hmmbuild_binary_path "$AF3_BIN/hmmbuild" \
  --hmmalign_binary_path "$AF3_BIN/hmmalign" \
  --nhmmer_binary_path "$AF3_BIN/nhmmer" \
  --json_path "$JSON_PATH" \
  --db_dir "$DB_DIR" \
  --model_dir "$MODEL_DIR" \
  --output_dir "$OUTPUT_DIR"

echo
echo "===== AF3-Staple strict V9.3B finished ====="
echo "OUTPUT_DIR=$OUTPUT_DIR"
