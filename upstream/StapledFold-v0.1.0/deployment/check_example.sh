#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 2 ]] || { echo 'Usage: bash deployment/check_example.sh ENV_PREFIX NEW_WORK'; exit 2; }
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
PREFIX="$(realpath -e -- "$1")"
WORK="$(realpath -m -- "$2")"
[[ ! -e "$WORK" ]] || { echo 'Work path must be new'; exit 1; }
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1 JAX_PLATFORMS=cpu
for key in ${!AF3_HF3_@}; do unset "$key"; done
mkdir -p "$WORK"
cp "$ROOT/examples/SB0260_G0_20_24_N/input.json" "$ROOT/examples/SB0260_G0_20_24_N/reference.json" "$WORK/"
"$PREFIX/bin/python" -u "$ROOT/scripts/round2_guidance/features.py" "$WORK"
"$PREFIX/bin/python" - "$ROOT" "$WORK" <<'PY'
import json,sys
from pathlib import Path
import numpy as np
root,work=map(Path,sys.argv[1:])
summary=json.loads((work/'feature_summary.json').read_text())
assert summary['status']=='FEATURE_INPUT_PASS'
assert summary['selected_bucket']==256
assert [x['seed'] for x in summary['seeds']]==[1,2,3,4,5,6]
with np.load(root/'examples/SB0260_G0_20_24_N/guidance.npz',allow_pickle=False) as old, np.load(work/'guidance.npz',allow_pickle=False) as new:
    assert set(old.files)==set(new.files)
    for name in old.files:
        assert old[name].dtype==new[name].dtype, name
        assert np.array_equal(old[name],new[name]), name
print('STAPLEDFOLD_EXAMPLE_GUIDANCE_PASS')
PY
