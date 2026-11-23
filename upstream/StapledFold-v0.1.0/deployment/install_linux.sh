#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 2 ]] || { echo 'Usage: bash deployment/install_linux.sh NEW_CONDA_PREFIX CCD_ARCHIVE'; exit 2; }
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
PREFIX="$(realpath -m -- "$1")"
CCD="$(realpath -e -- "$2")"
CONDA_BIN="${CONDA_EXE:-conda}"
[[ "$(uname -s)" == Linux && "$(uname -m)" == x86_64 ]] || { echo 'Linux x86_64 required'; exit 1; }
[[ ! -e "$PREFIX" ]] || { echo "Refusing existing environment: $PREFIX"; exit 1; }
if command -v python3 >/dev/null 2>&1; then BOOTSTRAP_PY=python3; else BOOTSTRAP_PY=python; fi
"$BOOTSTRAP_PY" "$ROOT/deployment/restore_ccd.py" "$CCD" --verify-only
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1
"$CONDA_BIN" create -y --override-channels -c conda-forge -p "$PREFIX" \
    python=3.11.13 pip cmake=3.31 ninja cxx-compiler git zlib
# Activation is needed for compiler variables and shared-library paths.
eval "$("$CONDA_BIN" shell.bash hook)"
conda activate "$PREFIX"
PY="$PREFIX/bin/python"
"$PY" -m pip install -c "$ROOT/deployment/constraints-observed.txt" \
    -r "$ROOT/deployment/requirements-inference.txt"
"$PY" -m pip install 'scikit-build-core==0.10.7' 'pybind11==2.12.0'
BUILD="$(mktemp -d "${TMPDIR:-/tmp}/StapledFold_build.XXXXXX")"
export ROOT BUILD
"$PY" - <<'PY'
import os, shutil
from pathlib import Path
source=Path(os.environ['ROOT'])/'src/alphafold3'
dest=Path(os.environ['BUILD'])/'alphafold3'
shutil.copytree(source,dest,ignore=shutil.ignore_patterns(
    '*.so','*.pyc','__pycache__','.git','build','dist','*.egg-info',
    '*.pickle','components.cif'))
print('BUILD_SOURCE='+str(dest))
PY
export CMAKE_BUILD_PARALLEL_LEVEL="${CMAKE_BUILD_PARALLEL_LEVEL:-4}"
test -f "$PREFIX/include/zlib.h"
test -f "$PREFIX/lib/libz.so"
export CMAKE_ARGS="${CMAKE_ARGS:-} -DZLIB_ROOT=$PREFIX -DZLIB_INCLUDE_DIR=$PREFIX/include -DZLIB_LIBRARY=$PREFIX/lib/libz.so"
"$PY" -m pip install --no-deps --no-build-isolation \
    --config-settings="build-dir=$BUILD/alphafold3/build_deploycheck" "$BUILD/alphafold3"
"$PY" "$ROOT/deployment/restore_ccd.py" "$CCD"
"$PY" -m pip check
JAX_PLATFORMS=cpu "$PY" - <<'PY'
import sys
from pathlib import Path
import alphafold3, alphafold3.cpp, jax
from alphafold3.constants import chemical_components
from alphafold3.common import folding_input
from alphafold3.model.network import diffusion_head
prefix=Path(sys.prefix).resolve()
for module in (alphafold3.cpp, folding_input, diffusion_head):
    path=Path(module.__file__).resolve()
    assert path.is_relative_to(prefix), path
    print('INSTALLED_MODULE', path)
ccd=chemical_components.Ccd()
assert 'ALA' in ccd
print('JAX_VERSION',jax.__version__)
print('STAPLEDFOLD_INSTALL_IMPORT_PASS')
PY
echo "NEW_ENVIRONMENT=$PREFIX"
echo "BUILD_DIRECTORY_RETAINED=$BUILD"
echo 'No GPU inference has been run.'
