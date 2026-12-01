#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
    echo "Usage: $0 INPUT_JSON GUIDANCE_NPZ OUTPUT_DIR MODEL_DIR BUCKET" >&2
    echo "Set STAPLEFOLD_PYTHON to the Python executable of your AF3 environment." >&2
    exit 2
fi

REPO_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
AF3_CODE="$REPO_ROOT/src/alphafold3"
# Prefer the current name; retain the former variable for compatibility.
AF3_PY="${STAPLEFOLD_PYTHON:-${STAPLEDFOLD_PYTHON:?Set STAPLEFOLD_PYTHON to your AF3 Python executable}}"

INPUT_JSON="$(realpath -e -- "$1")"
GUIDANCE_NPZ="$(realpath -e -- "$2")"
OUTPUT_DIR="$(realpath -m -- "$3")"
MODEL_DIR="$(realpath -e -- "$4")"
BUCKET="$5"

[[ -x "$AF3_PY" ]] || { echo "Python executable not found" >&2; exit 1; }
[[ -f "$INPUT_JSON" && -s "$GUIDANCE_NPZ" ]] || exit 1
[[ -d "$MODEL_DIR" ]] || exit 1
[[ -f "$AF3_CODE/run_alphafold.py" ]] || exit 1
[[ "$BUCKET" =~ ^[1-9][0-9]*$ ]] || {
    echo "BUCKET must be a positive integer from feature inspection" >&2
    exit 1
}

# Require a fresh output path to preserve existing predictions.
[[ ! -e "$OUTPUT_DIR" ]] || {
    echo "Output path already exists; choose a new path: $OUTPUT_DIR" >&2
    exit 1
}

export PYTHONNOUSERSITE=1
export PYTHONPATH="$AF3_CODE/src"
export PATH="$(dirname -- "$AF3_PY"):$PATH"
export CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:-0}"
export XLA_PYTHON_CLIENT_PREALLOCATE=false

unset PYTHONHOME JAX_PLATFORMS
for key in ${!AF3_HF3_@}; do unset "$key"; done

export AF3_HF3_V9_FRAGMENT_GUIDANCE_NPZ="$GUIDANCE_NPZ"
export AF3_HF3_V9_ENABLE=1
export AF3_HF3_EXTRA_COV_ENABLE=0
export AF3_HF3_V9_LOCAL_FRAME=0
export AF3_HF3_V9_GROUP_CROSSLINK_ENABLE=0
export AF3_HF3_V9_SCHEDULE=late_window
export AF3_HF3_V9_LATE_WINDOW_START=0.40
export AF3_HF3_V9_BETA_MAX=0.400
export AF3_HF3_V9_BETA_MIN=0.000
export AF3_HF3_V9_BETA_POWER=1.0
export AF3_HF3_V9_MAX_STEP=1.00
export AF3_HF3_V10_TOPOLOGY_ENABLE=0
export AF3_HF3_V11_ENABLE=0

exec "$AF3_PY" -u "$AF3_CODE/run_alphafold.py" \
    --json_path="$INPUT_JSON" \
    --output_dir="$OUTPUT_DIR" \
    --model_dir="$MODEL_DIR" \
    --run_data_pipeline=false \
    --run_inference=true \
    --num_diffusion_samples=5 \
    --num_recycles=10 \
    --buckets="$BUCKET"
