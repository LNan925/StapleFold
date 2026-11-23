#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 3 ]] || { echo 'Usage: bash deployment/run_validation.sh ENV_PREFIX MODEL_DIR NEW_RUN_DIR'; exit 2; }
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
PREFIX="$(realpath -e -- "$1")"
MODEL_DIR="$(realpath -e -- "$2")"
RUN="$(realpath -m -- "$3")"
[[ ! -e "$RUN" ]] || { echo 'Run directory must be new. Failed runs are preserved.'; exit 1; }
[[ -d "$MODEL_DIR" && -x "$PREFIX/bin/python" ]] || exit 1
mkdir -p "$RUN"
exec > >(tee "$RUN/validation.log") 2>&1
trap 'rc=$?; if [[ $rc -ne 0 ]]; then printf "FAILED exit=%s\n" "$rc" > "$RUN/FAILED.txt"; fi' EXIT
unset PYTHONPATH PYTHONHOME JAX_PLATFORMS
export PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:-0}"
export STAPLEDFOLD_PYTHON="$PREFIX/bin/python"
export ROOT RUN
"$PREFIX/bin/python" -m pip check
"$PREFIX/bin/python" -m pip freeze > "$RUN/pip_freeze.txt"
nvidia-smi > "$RUN/nvidia_smi.txt"
JAX_PLATFORMS=cuda "$PREFIX/bin/python" - <<'PY'
import hashlib,json,os,sys,platform,subprocess
from pathlib import Path
import jax
import alphafold3.cpp
from alphafold3.common import folding_input
from alphafold3.model.network import diffusion_head
root,run=Path(os.environ['ROOT']),Path(os.environ['RUN'])
expected={r['path']:r['sha256'] for r in json.loads((root/'deployment/runtime_resources.json').read_text())}
sources={'run_alphafold.py':root/'src/alphafold3/run_alphafold.py',
         'src/alphafold3/common/folding_input.py':Path(folding_input.__file__),
         'src/alphafold3/model/network/diffusion_head.py':Path(diffusion_head.__file__)}
hashes={name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in sources.items()}
if any(hashes[k]!=expected[k] for k in hashes): raise RuntimeError('Installed source differs from validated source hashes')
for module in (alphafold3.cpp,folding_input,diffusion_head):
    if not Path(module.__file__).resolve().is_relative_to(Path(sys.prefix).resolve()):
        raise RuntimeError('Module is outside selected environment')
devices=jax.devices()
if not any(d.platform=='gpu' for d in devices): raise RuntimeError('No JAX GPU device')
report=dict(python=sys.executable,python_version=platform.python_version(),platform=platform.platform(),
            jax=jax.__version__,devices=[str(d) for d in devices],
            cuda_visible_devices=os.environ['CUDA_VISIBLE_DEVICES'],source_sha256=hashes)
try:
    report['repository_commit']=subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip()
except (OSError,subprocess.CalledProcessError):
    report['repository_commit']=None
report['deployment_script_sha256']={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest()
    for p in [root/'deployment/run_validation.sh',root/'deployment/validate_outputs.py',
              root/'scripts/round2_guidance/features.py',root/'scripts/round2_guidance/token_mapping.py']}
(run/'runtime.json').write_text(json.dumps(report,indent=2)+'\n')
print('GPU_AND_SOURCE_PREFLIGHT_PASS')
PY
bash "$ROOT/deployment/check_example.sh" "$PREFIX" "$RUN/work"
BUCKET="$("$PREFIX/bin/python" -c 'import json,sys;print(json.load(open(sys.argv[1]))["selected_bucket"])' "$RUN/work/feature_summary.json")"
bash "$ROOT/deployment/run_installed_inference.sh" \
    "$RUN/work/input.json" "$RUN/work/guidance.npz" "$RUN/predictions" "$MODEL_DIR" "$BUCKET"
"$PREFIX/bin/python" "$ROOT/deployment/validate_outputs.py" \
    --input "$RUN/work/input.json" --output "$RUN/predictions" --report "$RUN/output_validation.json"
tar -czf "$RUN/evidence.tar.gz" -C "$RUN" \
    runtime.json pip_freeze.txt nvidia_smi.txt output_validation.json \
    work/feature_summary.json work/input.json work/reference.json work/guidance.npz
echo 'STAPLEDFOLD_FULL_VALIDATION_PASS' | tee "$RUN/COMPLETE.txt"
echo "EVIDENCE_ARCHIVE=$RUN/evidence.tar.gz"
sha256sum "$RUN/evidence.tar.gz"
