from __future__ import annotations

from pathlib import Path

from alphafold3.common import folding_input
from alphafold3.constants import chemical_components
from alphafold3.constants import mmcif_names
from alphafold3.data import featurisation
from alphafold3.model import feat_batch


ROOT = Path("/data/LN_project/af3_staple_bondorder")

TESTDIR = ROOT / "work" / "bondorder_stage2a_mapping"

CASES = (
    ("legacy", TESTDIR / "legacy.json", None, "?"),
    ("single", TESTDIR / "single.json", 1, "SING"),
    ("double", TESTDIR / "double.json", 2, "DOUB"),
)

EXPECTED_ENDPOINTS = {
    ("B", "4", None, "C1"),
    ("B", "8", None, "N4"),
}


def run_case(
    label: str,
    json_path: Path,
    expected_bond_order: int | None,
    expected_value_order: str,
) -> None:

  print()
  print("=" * 72)
  print("CASE =", label)
  print("=" * 72)

  fold_input = folding_input.Input.from_json(
      json_path.read_text(),
      json_path=json_path,
  )

  parsed = fold_input.extra_covalent_atom_pairs

  if not parsed or len(parsed) != 1:
    raise RuntimeError(
        f"{label}: expected exactly one extra covalent pair"
    )

  atom1, atom2, target_dist, bond_type, bond_order = parsed[0]

  print("parsed atom1 =", atom1)
  print("parsed atom2 =", atom2)
  print("parsed targetDistance =", target_dist)
  print("parsed bondType =", bond_type)
  print("parsed bondOrder =", bond_order)

  if bond_order != expected_bond_order:
    raise RuntimeError(
        f"{label}: parsed bondOrder {bond_order!r} "
        f"!= {expected_bond_order!r}"
    )

  ccd = chemical_components.Ccd(
      user_ccd=fold_input.user_ccd,
  )

  raw_batches = featurisation.featurise_input(
      fold_input=fold_input,
      ccd=ccd,
      buckets=None,
      verbose=False,
  )

  if len(raw_batches) != 1:
    raise RuntimeError(
        f"{label}: expected one featurised batch"
    )

  batch = feat_batch.Batch.from_data_dict(
      raw_batches[0]
  )

  s = batch.convert_model_output.empty_output_struc

  print()
  print("===== OUTPUT STRUCTURE =====")
  print("structure =", s.name)
  print("num_atoms =", s.num_atoms)
  print("num_bonds =", s.bonds_table.size)

  if s.bonds_table.size < 1:
    raise RuntimeError(
        f"{label}: output structure contains no bonds"
    )

  atom_by_key = {
      int(key): atom_id
      for key, atom_id in zip(
          s.atom_key,
          s.atom_ids,
          strict=True,
      )
  }

  matches = []

  print()
  print("===== ALL OUTPUT BONDS =====")

  for idx in range(s.bonds_table.size):

    from_key = int(
        s.bonds_table.from_atom_key[idx]
    )
    dest_key = int(
        s.bonds_table.dest_atom_key[idx]
    )

    from_atom = atom_by_key[from_key]
    dest_atom = atom_by_key[dest_key]

    bond_type_out = str(
        s.bonds_table.type[idx]
    )
    value_order = str(
        s.bonds_table.value_order[idx]
    )

    print(
        f"bond[{idx}] "
        f"{from_atom} -- {dest_atom} "
        f"type={bond_type_out} "
        f"value_order={value_order}"
    )

    endpoints = {
        from_atom,
        dest_atom,
    }

    if endpoints == EXPECTED_ENDPOINTS:
      matches.append(
          (
              idx,
              from_atom,
              dest_atom,
              bond_type_out,
              value_order,
          )
      )

  print()
  print(
      "matching extra covalent bonds =",
      len(matches),
  )

  if len(matches) != 1:
    raise RuntimeError(
        f"{label}: expected exactly one matching output bond, "
        f"got {len(matches)}"
    )

  (
      idx,
      from_atom,
      dest_atom,
      bond_type_out,
      value_order,
  ) = matches[0]

  print("matched index =", idx)
  print("matched from =", from_atom)
  print("matched dest =", dest_atom)
  print("matched type =", bond_type_out)
  print("matched value_order =", value_order)

  if bond_type_out != mmcif_names.COVALENT_BOND:
    raise RuntimeError(
        f"{label}: expected conn type "
        f"{mmcif_names.COVALENT_BOND!r}, got {bond_type_out!r}"
    )

  if value_order != expected_value_order:
    raise RuntimeError(
        f"{label}: expected value_order "
        f"{expected_value_order!r}, got {value_order!r}"
    )

  print()
  print(
      "OUTPUT_BOND_INJECTION_PASS "
      f"case={label} "
      f"bondOrder={expected_bond_order!r} "
      f"valueOrder={value_order}"
  )


def main():

  print("=" * 72)
  print("STAGE 4B OUTPUT BOND INJECTION TEST")
  print("=" * 72)

  for case in CASES:
    run_case(*case)

  print()
  print("=" * 72)
  print("STAGE4B_OUTPUT_BOND_INJECTION_PASS")
  print("=" * 72)


if __name__ == "__main__":
  main()
