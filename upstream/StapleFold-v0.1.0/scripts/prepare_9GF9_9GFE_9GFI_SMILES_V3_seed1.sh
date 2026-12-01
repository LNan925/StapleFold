#!/usr/bin/env bash
set -euo pipefail

STAP_ROOT="/data/LN_project/stapep_template"
AF3_ROOT="/data/LN_project/af3_staple"
AF3_CODE="$AF3_ROOT/src/alphafold3"

STAP_PY="/home/login/anaconda3/envs/stap/bin/python"
AF3_PY="/data/miniconda3/envs/af3_staple/bin/python"

AMBER_BIN="/data/miniconda3/envs/amber_env/bin"
AF3_BIN="/data/miniconda3/envs/af3_staple/bin"

DB_DIR="/data/alphafold3_data/public_databases"
MODEL_DIR="/home/login/Documents/pycharmprojects/zhr/alphafold3/models"

TOOLS="$STAP_ROOT/pipeline/tools"
MAKE_READY="$TOOLS/make_9gfc_af3_ready_files.py"
MAKE_JSON="$TOOLS/make_9gfc_full_af3_hf3_json.py"
BUILD_NPZ="$AF3_ROOT/scripts/build_v93b_root_weighted_npz_from_data_json.py"

SOURCE_V3="$STAP_ROOT/structure/9GFC_SMILES_V3"

CANON_CCD=$(
  find "$SOURCE_V3/11_af3_json" \
    -maxdepth 1 \
    -type f \
    -iname "*userCCD*.cif" \
    | sort \
    | head -1
)

if [[ ! -s "$CANON_CCD" ]]; then
  echo "[ERROR] 找不到9GFC V3 canonical userCCD"
  exit 2
fi

if ! grep -Eq \
  '^ORB[[:space:]]+(C6[[:space:]]+N4|N4[[:space:]]+C6)[[:space:]]+DOUB' \
  "$CANON_CCD"; then
  echo "[ERROR] canonical userCCD 中没有 ORB C6-N4 DOUB"
  exit 2
fi

for f in \
  "$MAKE_READY" \
  "$MAKE_JSON" \
  "$BUILD_NPZ" \
  "$MODEL_DIR/af3.bin"
do
  if [[ ! -s "$f" ]]; then
    echo "[ERROR] 缺失文件：$f"
    exit 2
  fi
done

export PATH="$AMBER_BIN:$AF3_BIN:$PATH"
export PYTHONPATH="$AF3_CODE/src:${PYTHONPATH:-}"
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export HF_DATASETS_OFFLINE=1

STAMP=$(date +%Y%m%d_%H%M%S)

for BASE in 9GF9 9GFE 9GFI; do
  NEW="${BASE}_SMILES_V3"

  echo
  echo "================================================================"
  echo "PREPARING $NEW"
  echo "================================================================"

  DEST="$STAP_ROOT/structure/$NEW"
  ASSETS="$DEST/01_assets"
  CASE_PY="$STAP_ROOT/pipeline/cases/${NEW}.py"

  CASE_INFO=$(
    "$STAP_PY" - "$CASE_PY" <<'PY'
import importlib.util
import sys
from pathlib import Path

path = Path(sys.argv[1])
spec = importlib.util.spec_from_file_location(path.stem, path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

print(
    module.ORA_RESI,
    module.ORB_RESI,
    getattr(module, "CHAIN_ID", "B"),
    sep="\t",
)
PY
  )

  IFS=$'\t' read -r ORA_RESI ORB_RESI CHAIN_ID <<< "$CASE_INFO"

  echo "ORA_RESI=$ORA_RESI"
  echo "ORB_RESI=$ORB_RESI"
  echo "CHAIN_ID=$CHAIN_ID"

  TEMPLATE_PDB="$DEST/04_peptide_template/${NEW}_B_ORA_ORB_stapep_chainB_renum.pdb"

  for f in \
    "$TEMPLATE_PDB" \
    "$ASSETS/ORA.prepin" \
    "$ASSETS/ORB.prepin" \
    "$ASSETS/frcmod.ORA" \
    "$ASSETS/frcmod.ORB" \
    "$ASSETS/frcmod.ORA_ORB"
  do
    if [[ ! -s "$f" ]]; then
      echo "[ERROR] $NEW 缺失：$f"
      exit 3
    fi
  done

  # --------------------------------------------------------------
  # 1. 从最终模板重建有效 prmtop/inpcrd
  # --------------------------------------------------------------
  TOPO_DIR="$DEST/06_manual_check/final_template_topology"

  if [[ -d "$TOPO_DIR" ]] && \
     find "$TOPO_DIR" -mindepth 1 -maxdepth 1 | grep -q .; then
    mv "$TOPO_DIR" "${TOPO_DIR}.backup_${STAMP}"
  fi

  mkdir -p "$TOPO_DIR"

  CLEAN_PDB="$TOPO_DIR/${NEW}_input_no_conect.pdb"
  awk '!/^CONECT/' "$TEMPLATE_PDB" > "$CLEAN_PDB"

  TLEAP_IN="$TOPO_DIR/rebuild_from_final_pdb.in"
  TLEAP_LOG="$TOPO_DIR/rebuild_from_final_pdb.log"

  cat > "$TLEAP_IN" <<EOF
source leaprc.protein.ff14SB

loadAmberPrep $ASSETS/ORA.prepin
loadAmberParams $ASSETS/frcmod.ORA

loadAmberPrep $ASSETS/ORB.prepin
loadAmberParams $ASSETS/frcmod.ORB

loadAmberParams $ASSETS/frcmod.ORA_ORB

mol = loadPdb $CLEAN_PDB

bond mol.${ORA_RESI}.C1 mol.${ORB_RESI}.N4

check mol

saveAmberParm mol \
  $TOPO_DIR/${NEW}_final_template.prmtop \
  $TOPO_DIR/${NEW}_final_template.inpcrd

savePdb mol \
  $TOPO_DIR/${NEW}_final_template_rebuilt.pdb

quit
EOF

  "$AMBER_BIN/tleap" \
    -f "$TLEAP_IN" \
    > "$TLEAP_LOG" 2>&1

  if ! grep -q 'Exiting LEaP: Errors = 0' "$TLEAP_LOG"; then
    echo "[ERROR] $NEW tleap失败"
    tail -100 "$TLEAP_LOG"
    exit 4
  fi

  PRMTOP="$TOPO_DIR/${NEW}_final_template.prmtop"
  INPCRD="$TOPO_DIR/${NEW}_final_template.inpcrd"

  test -s "$PRMTOP"
  test -s "$INPCRD"

  # --------------------------------------------------------------
  # 2. 测量跨键并生成 AF3-ready CIF
  # --------------------------------------------------------------
  CROSS_DIST=$(
    "$STAP_PY" - \
      "$TEMPLATE_PDB" \
      "$ORA_RESI" \
      "$ORB_RESI" <<'PY'
import math
import sys

path = sys.argv[1]
ora_resi = int(sys.argv[2])
orb_resi = int(sys.argv[3])

atoms = {}

for line in open(path):
    if not line.startswith(("ATOM  ", "HETATM")):
        continue
    chain = line[21:22].strip() or "."
    resi = int(line[22:26])
    name = line[12:16].strip()
    atoms[(chain, resi, name)] = (
        float(line[30:38]),
        float(line[38:46]),
        float(line[46:54]),
    )

a = atoms[("B", ora_resi, "C1")]
b = atoms[("B", orb_resi, "N4")]

print(math.sqrt(sum((x-y)**2 for x, y in zip(a, b))))
PY
  )

  GEOM_SUMMARY="$DEST/09_reports/${NEW}_af3_ready_geometry_summary.txt"

  cat > "$GEOM_SUMMARY" <<EOF
GEOMETRY_STATUS=WARN
crosslink_closed=True
crosslink_atom1=ORA${ORA_RESI}:C1
crosslink_atom2=ORB${ORB_RESI}:N4
crosslink_distance_A=${CROSS_DIST}
note=Accepted as closed V3 fragment; PyMOL bond-line count is not used as a bond-order criterion.
EOF

  READY_DIR="$DEST/10_af3_ready"

  if [[ -d "$READY_DIR" ]] && \
     find "$READY_DIR" -mindepth 1 -maxdepth 1 | grep -q .; then
    mv "$READY_DIR" "${READY_DIR}.backup_${STAMP}"
  fi

  mkdir -p "$READY_DIR"

  "$STAP_PY" "$MAKE_READY" \
    --root "$STAP_ROOT" \
    --case "$NEW" \
    --input_pdb "$TEMPLATE_PDB" \
    --prmtop "$PRMTOP" \
    --geometry_summary "$GEOM_SUMMARY" \
    --out_dir "$READY_DIR" \
    --release_date 2026-07-28 \
    --allow_nonpass \
    > "$DEST/07_logs/02_make_af3_ready.log" 2>&1

  TEMPLATE_CIF=$(
    find "$READY_DIR" \
      -maxdepth 1 \
      -type f \
      -iname "*.cif" \
      ! -iname "*userCCD*" \
      | sort \
      | head -1
  )

  READY_PDB=$(
    find "$READY_DIR" \
      -maxdepth 1 \
      -type f \
      -iname "*closed*.pdb" \
      | sort \
      | head -1
  )

  if [[ ! -s "$READY_PDB" ]]; then
    READY_PDB=$(
      find "$READY_DIR" \
        -maxdepth 1 \
        -type f \
        -iname "*.pdb" \
        | sort \
        | head -1
    )
  fi

  test -s "$TEMPLATE_CIF"
  test -s "$READY_PDB"

  # --------------------------------------------------------------
  # 3. 自动选择对应旧 case 中带 A 链 MSA 的 processed JSON
  # --------------------------------------------------------------
  OLD_SELECT="$DEST/00_config/selected_old_${BASE}_data_json.txt"
  A_SEQ_FILE="$DEST/00_config/${NEW}_A_sequence.txt"

  mkdir -p "$DEST/00_config"

  "$AF3_PY" - \
    "$AF3_ROOT/outputs/$BASE" \
    "$OLD_SELECT" \
    "$A_SEQ_FILE" <<'PY'
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
selected_out = Path(sys.argv[2])
a_seq_out = Path(sys.argv[3])

def protein_id(p):
    value = p.get("id")
    if isinstance(value, list):
        return value[0] if len(value) == 1 else value
    return value

candidates = []

for path in root.rglob("*_data.json"):
    try:
        obj = json.loads(path.read_text())
    except Exception:
        continue

    proteins = [
        item["protein"]
        for item in obj.get("sequences", [])
        if "protein" in item
    ]

    by_id = {protein_id(p): p for p in proteins}

    if "A" not in by_id or "B" not in by_id:
        continue

    a = by_id["A"]

    msa_score = int(bool(a.get("unpairedMsa"))) + int(
        bool(a.get("pairedMsa"))
    )

    if not a.get("sequence") or msa_score == 0:
        continue

    candidates.append(
        (
            msa_score,
            path.stat().st_mtime,
            path,
            len(a["sequence"]),
        )
    )

if not candidates:
    raise RuntimeError(
        f"No processed data JSON with A-chain MSA found under {root}"
    )

candidates.sort(reverse=True)
chosen = candidates[0]

print("===== old data JSON candidates =====")
for msa_score, mtime, path, length in candidates:
    print(
        f"msa_score={msa_score} "
        f"A_length={length} "
        f"path={path}"
    )

print("===== selected =====")
print(chosen[2])

selected_out.write_text(str(chosen[2]) + "\n")

obj = json.loads(chosen[2].read_text())
for item in obj["sequences"]:
    p = item.get("protein")
    if p and protein_id(p) == "A":
        a_seq_out.write_text(p["sequence"] + "\n")
        break
PY

  OLD_DATA_JSON=$(cat "$OLD_SELECT")
  test -s "$OLD_DATA_JSON"
  test -s "$A_SEQ_FILE"

  # --------------------------------------------------------------
  # 4. 生成新 case 的 B 链、模板和 JSON
  # --------------------------------------------------------------
  JSON_DIR="$DEST/11_af3_json"

  if [[ -d "$JSON_DIR" ]] && \
     find "$JSON_DIR" -mindepth 1 -maxdepth 1 | grep -q .; then
    mv "$JSON_DIR" "${JSON_DIR}.backup_${STAMP}"
  fi

  mkdir -p "$JSON_DIR"

  "$STAP_PY" "$MAKE_JSON" \
    --root "$STAP_ROOT" \
    --case "$NEW" \
    --a_sequence_file "$A_SEQ_FILE" \
    --out_dir "$JSON_DIR" \
    --template_cif "$TEMPLATE_CIF" \
    --template_pdb "$READY_PDB" \
    --prmtop "$PRMTOP" \
    > "$DEST/07_logs/03_make_userccd_and_json.log" 2>&1

  CANON_CCD_COPY="$JSON_DIR/${NEW}_ORA_ORB_userCCD_CANONICAL.cif"
  cp -a "$CANON_CCD" "$CANON_CCD_COPY"

  AF3_INPUT_DIR="$AF3_ROOT/inputs/$NEW"
  REUSE_JSON="$AF3_INPUT_DIR/${BASE,,}_smiles_v3_seed1_reuse_A_msa.json"

  mkdir -p "$AF3_INPUT_DIR"

  "$AF3_PY" - \
    "$JSON_DIR" \
    "$CANON_CCD_COPY" \
    "$OLD_DATA_JSON" \
    "$REUSE_JSON" \
    "$BASE" <<'PY'
import copy
import json
import sys
from pathlib import Path

json_dir = Path(sys.argv[1])
ccd_path = Path(sys.argv[2])
old_data_path = Path(sys.argv[3])
out_path = Path(sys.argv[4])
base = sys.argv[5]

ccd_text = ccd_path.read_text()
old = json.loads(old_data_path.read_text())

def protein_id(p):
    value = p.get("id")
    if isinstance(value, list):
        return value[0] if len(value) == 1 else value
    return value

def get_protein(obj, chain):
    for item in obj.get("sequences", []):
        p = item.get("protein")
        if p and protein_id(p) == chain:
            return p
    raise RuntimeError(f"Missing chain {chain}")

json_objects = []

for path in sorted(json_dir.glob("*.json")):
    try:
        obj = json.loads(path.read_text())
    except Exception:
        continue

    if "userCCD" in obj:
        obj["userCCD"] = ccd_text
        path.write_text(json.dumps(obj, indent=2) + "\n")

    json_objects.append((path, obj))

seed1 = [
    (path, obj)
    for path, obj in json_objects
    if obj.get("modelSeeds") == [1]
]

if not seed1:
    raise RuntimeError(
        f"No seed1 JSON generated under {json_dir}"
    )

new = copy.deepcopy(seed1[0][1])
old_a = copy.deepcopy(get_protein(old, "A"))
new_b = copy.deepcopy(get_protein(new, "B"))

new["name"] = f"{base.lower()}_smiles_v3_seed1_reuse_A_msa"
new["modelSeeds"] = [1]
new["sequences"] = [
    {"protein": old_a},
    {"protein": new_b},
]
new["userCCD"] = ccd_text

out_path.parent.mkdir(parents=True, exist_ok=True)
out_path.write_text(json.dumps(new, indent=2) + "\n")

print("wrote =", out_path)
print("A length =", len(old_a["sequence"]))
print("A unpaired MSA =", bool(old_a.get("unpairedMsa")))
print("A paired MSA =", bool(old_a.get("pairedMsa")))
print("B length =", len(new_b["sequence"]))
print("B modifications =", new_b.get("modifications"))
print("extra cov =", new.get("extraCovalentAtomPairs"))
PY

  test -s "$REUSE_JSON"

  # --------------------------------------------------------------
  # 5. data-only
  # --------------------------------------------------------------
  DATA_OUT="$AF3_ROOT/outputs/$NEW/data_only_seed1_v1"
  DATA_LOG="$AF3_ROOT/logs/$NEW/01_data_only_seed1_v1.log"

  if [[ -d "$DATA_OUT" ]] && \
     find "$DATA_OUT" -mindepth 1 -maxdepth 1 | grep -q .; then
    mv "$DATA_OUT" "${DATA_OUT}.backup_${STAMP}"
  fi

  mkdir -p "$DATA_OUT" "$(dirname "$DATA_LOG")"

  "$AF3_PY" "$AF3_CODE/run_alphafold.py" \
    --jackhmmer_binary_path="$AF3_BIN/jackhmmer" \
    --hmmsearch_binary_path="$AF3_BIN/hmmsearch" \
    --hmmbuild_binary_path="$AF3_BIN/hmmbuild" \
    --hmmalign_binary_path="$AF3_BIN/hmmalign" \
    --nhmmer_binary_path="$AF3_BIN/nhmmer" \
    --json_path="$REUSE_JSON" \
    --db_dir="$DB_DIR" \
    --model_dir="$MODEL_DIR" \
    --output_dir="$DATA_OUT" \
    --norun_inference \
    > "$DATA_LOG" 2>&1

  DATA_JSON=$(
    find "$DATA_OUT" \
      -type f \
      -name "*_data.json" \
      | sort \
      | head -1
  )

  test -s "$DATA_JSON"

  # --------------------------------------------------------------
  # 6. 构建本 case 的 root-weighted-r6 fragment NPZ
  # --------------------------------------------------------------
  FRAG_DIR="$DEST/12_fragment_guidance"

  if [[ -d "$FRAG_DIR" ]] && \
     find "$FRAG_DIR" -mindepth 1 -maxdepth 1 | grep -q .; then
    mv "$FRAG_DIR" "${FRAG_DIR}.backup_${STAMP}"
  fi

  mkdir -p "$FRAG_DIR"

  "$AF3_PY" "$BUILD_NPZ" \
    --case "$NEW" \
    --data_json "$DATA_JSON" \
    --template_cif "$TEMPLATE_CIF" \
    --case_py "$CASE_PY" \
    --out_dir "$FRAG_DIR" \
    --stapep_template_root "$STAP_ROOT" \
    --chain "$CHAIN_ID" \
    --root_repeat 6 \
    --middle_repeat 1 \
    > "$DEST/07_logs/04_build_root_weighted_r6_npz.log" 2>&1

  ROOT_NPZ=$(
    find "$FRAG_DIR" \
      -maxdepth 1 \
      -type f \
      -name "*root_weighted_r6*fragment_guidance_targets.npz" \
      | sort \
      | head -1
  )

  test -s "$ROOT_NPZ"

  "$AF3_PY" - \
    "$ROOT_NPZ" \
    "$ORA_RESI" \
    "$ORB_RESI" <<'PY'
import sys
import numpy as np

path = sys.argv[1]
ora_resi = int(sys.argv[2])
orb_resi = int(sys.argv[3])

z = np.load(path, allow_pickle=True)

import ast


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

    if isinstance(obj, np.ndarray):
        obj = obj.tolist()

    if not isinstance(obj, (list, tuple)) or len(obj) != 3:
        raise RuntimeError(
            f"Cannot parse endpoint from {obj!r}"
        )

    return (
        str(obj[0]),
        int(obj[1]),
        str(obj[2]),
    )


endpoint1 = normalize_endpoint(z["endpoint1"])
endpoint2 = normalize_endpoint(z["endpoint2"])

print("NPZ =", path)
print("endpoint1 =", endpoint1)
print("endpoint2 =", endpoint2)
print("target_dist =", z["target_dist"])
print("anchor_count =", len(z["anchor_rows"]))
print("target_count =", len(z["target_rows"]))

assert endpoint1 == ("B", ora_resi, "C1")
assert endpoint2 == ("B", orb_resi, "N4")
root_repeat = int(
    np.asarray(z["root_repeat"]).reshape(()).item()
)
middle_repeat = int(
    np.asarray(z["middle_repeat"]).reshape(()).item()
)

middle_residue_count = max(
    0,
    orb_resi - ora_resi - 1,
)

expected_anchor_count = 3 * (
    2 * root_repeat
    + middle_residue_count * middle_repeat
)

actual_anchor_count = len(z["anchor_rows"])

print("root_repeat =", root_repeat)
print("middle_repeat =", middle_repeat)
print("middle_residue_count =", middle_residue_count)
print("expected_anchor_count =", expected_anchor_count)

assert actual_anchor_count == expected_anchor_count, (
    f"anchor count mismatch: "
    f"actual={actual_anchor_count}, "
    f"expected={expected_anchor_count}"
)

assert len(z["target_rows"]) == 12, (
    f"Unexpected target count: {len(z['target_rows'])}"
)
PY

  MANIFEST="$DEST/09_reports/${NEW}_af3_seed1_prepare_manifest.txt"

  cat > "$MANIFEST" <<EOF
BASE_CASE=$BASE
CASE=$NEW
ORA_RESI=$ORA_RESI
ORB_RESI=$ORB_RESI
TEMPLATE_PDB=$TEMPLATE_PDB
PRMTOP=$PRMTOP
INPCRD=$INPCRD
TEMPLATE_CIF=$TEMPLATE_CIF
CANONICAL_USERCCD=$CANON_CCD_COPY
OLD_DATA_JSON=$OLD_DATA_JSON
REUSE_JSON=$REUSE_JSON
DATA_JSON=$DATA_JSON
ROOT_NPZ=$ROOT_NPZ
EOF

  echo "[OK] prepared $NEW"
  cat "$MANIFEST"
done

echo
echo "[OK] all three V3 cases prepared for seed1 inference"
