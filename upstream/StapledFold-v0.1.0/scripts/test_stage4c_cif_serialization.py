from __future__ import annotations

from pathlib import Path

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.data import featurisation
from alphafold3.model import feat_batch
from alphafold3.structure import mmcif


ROOT = Path(
    "/data/LN_project/af3_staple_bondorder"
)

TESTDIR = (
    ROOT
    / "work"
    / "bondorder_stage2a_mapping"
)

OUTDIR = (
    ROOT
    / "results"
    / "bondorder_stage4c_cif_serialization"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True,
)

CASES = (
    (
        "legacy",
        TESTDIR / "legacy.json",
        None,
        "?",
    ),
    (
        "single",
        TESTDIR / "single.json",
        1,
        "SING",
    ),
    (
        "double",
        TESTDIR / "double.json",
        2,
        "DOUB",
    ),
)

EXPECTED_ATOM1 = (
    "B",
    "4",
    "C1",
)

EXPECTED_ATOM2 = (
    "B",
    "8",
    "N4",
)


def get_column(
    cif,
    key: str,
):
  if key not in cif:
    raise RuntimeError(
        f"mmCIF missing required column: {key}"
    )

  return list(cif[key])


def find_target_rows(
    cif,
):
  chain1 = get_column(
      cif,
      "_struct_conn.ptnr1_label_asym_id",
  )
  seq1 = get_column(
      cif,
      "_struct_conn.ptnr1_label_seq_id",
  )
  atom1 = get_column(
      cif,
      "_struct_conn.ptnr1_label_atom_id",
  )

  chain2 = get_column(
      cif,
      "_struct_conn.ptnr2_label_asym_id",
  )
  seq2 = get_column(
      cif,
      "_struct_conn.ptnr2_label_seq_id",
  )
  atom2 = get_column(
      cif,
      "_struct_conn.ptnr2_label_atom_id",
  )

  conn_type = get_column(
      cif,
      "_struct_conn.conn_type_id",
  )
  value_order = get_column(
      cif,
      "_struct_conn.pdbx_value_order",
  )
  conn_id = get_column(
      cif,
      "_struct_conn.id",
  )

  lengths = {
      len(chain1),
      len(seq1),
      len(atom1),
      len(chain2),
      len(seq2),
      len(atom2),
      len(conn_type),
      len(value_order),
      len(conn_id),
  }

  if len(lengths) != 1:
    raise RuntimeError(
        "Inconsistent _struct_conn column lengths: "
        f"{sorted(lengths)}"
    )

  rows = []

  for i in range(len(chain1)):
    p1 = (
        str(chain1[i]),
        str(seq1[i]),
        str(atom1[i]),
    )

    p2 = (
        str(chain2[i]),
        str(seq2[i]),
        str(atom2[i]),
    )

    endpoints = {
        p1,
        p2,
    }

    expected = {
        EXPECTED_ATOM1,
        EXPECTED_ATOM2,
    }

    print(
        f"struct_conn[{i}] "
        f"id={conn_id[i]} "
        f"{p1} -- {p2} "
        f"type={conn_type[i]} "
        f"value_order={value_order[i]}"
    )

    if endpoints == expected:
      rows.append(
          {
              "index": i,
              "id": str(conn_id[i]),
              "atom1": p1,
              "atom2": p2,
              "type": str(conn_type[i]),
              "value_order": str(
                  value_order[i]
              ),
          }
      )

  return rows


def run_case(
    label: str,
    json_path: Path,
    expected_bond_order: int | None,
    expected_value_order: str,
):

  print()
  print("=" * 76)
  print("CASE =", label)
  print("=" * 76)

  # ========================================================
  # 1. JSON -> real pipeline
  # ========================================================

  fold_input = folding_input.Input.from_json(
      json_path.read_text(),
      json_path=json_path,
  )

  pair = (
      fold_input
      .extra_covalent_atom_pairs[0]
  )

  (
      atom1,
      atom2,
      target_distance,
      bond_type,
      bond_order,
  ) = pair

  print()
  print("===== INPUT =====")
  print("atom1 =", atom1)
  print("atom2 =", atom2)
  print(
      "targetDistance =",
      target_distance,
  )
  print("bondType =", bond_type)
  print("bondOrder =", bond_order)

  if bond_order != expected_bond_order:
    raise RuntimeError(
        f"{label}: parsed bondOrder "
        f"{bond_order!r} != "
        f"{expected_bond_order!r}"
    )

  ccd = chemical_components.Ccd(
      user_ccd=fold_input.user_ccd,
  )

  raw_batches = (
      featurisation.featurise_input(
          fold_input=fold_input,
          ccd=ccd,
          buckets=None,
          verbose=False,
      )
  )

  if len(raw_batches) != 1:
    raise RuntimeError(
        f"{label}: expected one batch"
    )

  batch = (
      feat_batch.Batch.from_data_dict(
          raw_batches[0]
      )
  )

  s = (
      batch
      .convert_model_output
      .empty_output_struc
  )

  print()
  print("===== STRUCTURE BEFORE CIF =====")
  print("name =", s.name)
  print("num_atoms =", s.num_atoms)
  print(
      "num_bonds =",
      s.bonds_table.size,
  )

  if s.bonds_table.size != 1:
    raise RuntimeError(
        f"{label}: expected exactly "
        f"one bond, got "
        f"{s.bonds_table.size}"
    )

  print(
      "structure value_order =",
      s.bonds_table.value_order.tolist(),
  )

  if (
      str(
          s.bonds_table.value_order[0]
      )
      != expected_value_order
  ):
    raise RuntimeError(
        f"{label}: Structure bond order "
        "incorrect before serialization"
    )

  print(
      "STRUCTURE_PRE_SERIALIZATION_PASS"
  )

  # ========================================================
  # 2. Structure -> in-memory mmCIF dictionary
  # ========================================================

  print()
  print("===== IN-MEMORY MMCIF =====")

  cif_obj = s.to_mmcif_dict()

  rows = find_target_rows(
      cif_obj
  )

  print(
      "matching rows =",
      len(rows),
  )

  if len(rows) != 1:
    raise RuntimeError(
        f"{label}: expected exactly one "
        "_struct_conn target row"
    )

  row = rows[0]

  if row["type"] != "covale":
    raise RuntimeError(
        f"{label}: expected covale, "
        f"got {row['type']!r}"
    )

  if (
      row["value_order"]
      != expected_value_order
  ):
    raise RuntimeError(
        f"{label}: expected "
        f"{expected_value_order!r}, "
        f"got {row['value_order']!r}"
    )

  print(
      "IN_MEMORY_MMCIF_PASS"
  )

  # ========================================================
  # 3. Actually serialize to disk
  # ========================================================

  cif_text = s.to_mmcif()

  out_path = (
      OUTDIR
      / f"{label}_output_structure.cif"
  )

  out_path.write_text(
      cif_text
  )

  print()
  print("===== DISK WRITE =====")
  print("path =", out_path)
  print(
      "size_bytes =",
      out_path.stat().st_size,
  )

  if (
      not out_path.exists()
      or out_path.stat().st_size == 0
  ):
    raise RuntimeError(
        f"{label}: CIF was not written"
    )

  print("CIF_DISK_WRITE_PASS")

  # ========================================================
  # 4. Read THE DISK FILE back through AF3 mmCIF parser
  # ========================================================

  print()
  print("===== DISK CIF RE-PARSE =====")

  disk_text = out_path.read_text()

  disk_cif = mmcif.from_string(
      disk_text
  )

  disk_rows = find_target_rows(
      disk_cif
  )

  print(
      "disk matching rows =",
      len(disk_rows),
  )

  if len(disk_rows) != 1:
    raise RuntimeError(
        f"{label}: disk CIF does not "
        "contain exactly one target bond"
    )

  disk_row = disk_rows[0]

  if disk_row["type"] != "covale":
    raise RuntimeError(
        f"{label}: disk CIF conn_type "
        f"is {disk_row['type']!r}"
    )

  if (
      disk_row["value_order"]
      != expected_value_order
  ):
    raise RuntimeError(
        f"{label}: DISK CIF expected "
        f"value_order="
        f"{expected_value_order!r}, "
        f"got "
        f"{disk_row['value_order']!r}"
    )

  print(
      "DISK_CIF_REPARSE_PASS"
  )

  print()
  print(
      "STAGE4C_CASE_PASS "
      f"case={label} "
      f"bondOrder={expected_bond_order!r} "
      f"valueOrder="
      f"{expected_value_order} "
      f"cif={out_path}"
  )


def main():

  print("=" * 76)
  print(
      "STAGE 4C REAL CIF SERIALIZATION TEST"
  )
  print("=" * 76)

  for case in CASES:
    run_case(*case)

  print()
  print("=" * 76)
  print(
      "STAGE4C_REAL_CIF_SERIALIZATION_PASS"
  )
  print("=" * 76)


if __name__ == "__main__":
  main()
