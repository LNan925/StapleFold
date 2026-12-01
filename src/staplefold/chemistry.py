"""Explicit complete-peptide chemical graphs for registered nonstandard chemistry."""
from __future__ import annotations

from .io import require


def graph_hash(spec):
    from .io import object_hash
    return object_hash({k: spec[k] for k in ("atoms", "bonds", "residues", "net_charge")})


def validate_graph(spec, names, crosslink):
    require(isinstance(spec, dict) and spec.get("schema_version") == 1, "Invalid chemical-graph schema")
    residues, atoms, bonds = spec["residues"], spec["atoms"], spec["bonds"]
    require([r["position"] for r in residues] == list(range(1, len(names)+1)), "Chemical-graph residue numbering mismatch")
    require([r["ccd"] for r in residues] == names, "Chemical graph does not match requested sequence")
    require([a["index"] for a in atoms] == list(range(len(atoms))), "Chemical-graph atom indices must be consecutive")
    lookup = {(a["residue"], a["name"]): a["index"] for a in atoms}
    require(len(lookup) == len(atoms), "Duplicate chemical-graph atom name")
    require(all(a["resname"] == names[a["residue"]-1] and a["element"] not in ("H", "D") for a in atoms), "Invalid heavy-atom identity in chemical graph")
    require(sum(a["formal_charge"] for a in atoms) == spec["net_charge"], "Chemical-graph formal charge mismatch")
    seen = set()
    for bond in bonds:
        pair = tuple(sorted(bond["atoms"]))
        require(len(pair) == 2 and pair[0] != pair[1] and pair not in seen and all(type(i) is int and 0 <= i < len(atoms) for i in pair), "Invalid or duplicate chemical-graph bond")
        require(bond["order"] in (1, 2, 3), "Invalid chemical-graph bond order")
        seen.add(pair)
    endpoints = [(r, a) for r, a in zip(crosslink["positions"], crosslink["atoms"], strict=True)]
    require(all(k in lookup for k in endpoints), "Crosslink endpoint absent from chemical graph")
    expected = set(lookup[k] for k in endpoints)
    staples = [b for b in bonds if b["kind"] == "staple"]
    require(len(staples) == 1 and set(staples[0]["atoms"]) == expected and staples[0]["order"] == crosslink["bond_order"], "Chemical-graph staple differs from requested connection")
    if "staple" in spec or crosslink["bond_order"] == 2:
        from .stereo_contract import validate_staple_reference
        validate_staple_reference(spec, crosslink)
    require(bool(spec.get("user_ccd_text")), "Registered graph chemistry needs complete matching userCCD definitions")


def residue_letter(spec, name):
    return spec.get("one_letter_codes", {}).get(name, "X")
