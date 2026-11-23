#!/usr/bin/env bash
# Recheck existing predictions; never run features or inference.
set -euo pipefail
[[ $# -eq 2 ]] || { echo 'Usage: bash deployment/validate_existing.sh ENV_PREFIX EXISTING_RUN'; exit 2; }
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
PREFIX="$(realpath -e -- "$1")"
RUN="$(realpath -e -- "$2")"
test -f "$RUN/work/input.json"
test -d "$RUN/predictions"
RECHECK="$(mktemp -d "$RUN/recheck.XXXXXX")"
exec > >(tee "$RECHECK/recheck.log") 2>&1
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1 JAX_PLATFORMS=cpu
echo "RECHECK_DIR=$RECHECK"
"$PREFIX/bin/python" -m unittest discover -s "$ROOT/deployment/tests" -p test_cif_parser.py -v
cp "$ROOT/deployment/validate_outputs.py" "$RECHECK/validate_outputs.py"
git -C "$ROOT" rev-parse HEAD > "$RECHECK/checker_commit.txt"
"$PREFIX/bin/python" "$ROOT/deployment/validate_outputs.py" \
    --input "$RUN/work/input.json" --output "$RUN/predictions" \
    --report "$RECHECK/output_validation.json"
tar -czf "$RECHECK/evidence.tar.gz" \
    -C "$RUN" runtime.json pip_freeze.txt nvidia_smi.txt \
    work/input.json work/reference.json work/guidance.npz work/feature_summary.json \
    -C "$RECHECK" output_validation.json checker_commit.txt validate_outputs.py
echo 'STAPLEDFOLD_RECOVERY_VALIDATION_PASS' | tee "$RECHECK/COMPLETE.txt"
echo "EVIDENCE_ARCHIVE=$RECHECK/evidence.tar.gz"
sha256sum "$RECHECK/evidence.tar.gz"
