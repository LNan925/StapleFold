"""Pure input assembly, independent of AF3/JAX and of campaign directories."""
from __future__ import annotations

import copy
import math
import re
from pathlib import Path

from .config import AA, ASSETS, BACK
from .io import chain_ids, require, sha256, write_json


def loop(prefix, fields, rows):
    def quote(value):
        value = str(value)
        if re.fullmatch(r"[A-Za-z0-9_.:+?-]+", value):
            return value
        require(not ("'" in value and '"' in value), "CIF value contains both quote styles")
        return '"' + value + '"' if "'" in value else "'" + value + "'"
    return "loop_\n" + "\n".join(prefix + f for f in fields) + "\n" + "\n".join(" ".join(quote(v) for v in row) for row in rows) + "\n#\n"


def read_peptide_pdb(path, expected_names, source_chain=None, aliases=None, cap_names=()):
    records = [line for line in Path(path).read_text(encoding="utf-8").splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    chains = {line[21:22] for line in records}
    if source_chain is None:
        require(len(chains) == 1, "Template must have one chain or specify template.pdb_chain")
        source_chain = next(iter(chains))
    require(source_chain in chains, f"Template chain {source_chain!r} not found")
    atoms, names, seen = [], {}, set()
    for line in records:
        if line[21:22] != source_chain:
            continue
        require(line[16:17] in (" ", "A") and not line[26:27].strip(), "Template alternate conformer or insertion code is unsupported")
        r, atom, name = int(line[22:26]), line[12:16].strip(), line[17:20].strip()
        name = (aliases or {}).get(name, name)
        require((r, atom) not in seen, f"Duplicate template atom: {r} {atom}")
        seen.add((r, atom))
        require(r not in names or names[r] == name, "Inconsistent template residue names")
        names[r] = name
        element = line[76:78].strip().upper()
        require(bool(element), f"Missing PDB element: {r} {atom}")
        xyz = [float(line[i:i+8]) for i in (30, 38, 46)]
        require(all(math.isfinite(v) for v in xyz), "Nonfinite template coordinates")
        if element not in ("H", "D"):
            atoms.append({"resi": r, "name": atom, "resname": name, "element": element, "xyz": xyz})
    require(sorted(names) == list(range(1, len(expected_names)+1)), "Template residues must be numbered 1..peptide length")
    require([names[i] for i in sorted(names)] == expected_names, "Template residue identities differ from requested peptide chemistry")
    keys = {(a["resi"], a["name"]) for a in atoms}
    require(all((i, a) in keys for i in names if names[i] not in cap_names for a in ("N", "CA", "C", "O")), "Template backbone atoms missing")
    return atoms


def ccd_blocks(text):
    blocks = {}
    for match in re.finditer(r"(?ms)^data_(\w+)\s*\n.*?(?=^data_|\Z)", text):
        name, block = match[1], match[0].strip()
        require(name not in blocks or blocks[name] == block, f"Conflicting CCD block: {name}")
        blocks[name] = block
    require(not text.strip() or blocks, "No data_ blocks found in user CCD")
    return blocks


def merge_ccd(*texts):
    blocks = {}
    for text in texts:
        for name, block in ccd_blocks(text or "").items():
            if name in blocks:
                require(re.sub(r"\s+", " ", blocks[name]) == re.sub(r"\s+", " ", block), f"Conflicting userCCD definitions for {name}")
            blocks[name] = block
    return "\n\n".join(blocks.values()) + ("\n" if blocks else "")


def unique_bonds(bonds):
    result, seen = [], set()
    for bond in bonds:
        require(len(bond) == 2 and all(len(a) == 3 for a in bond), "Invalid bondedAtomPairs entry")
        key = tuple(sorted(tuple(a) for a in bond))
        if key not in seen:
            result.append(bond)
            seen.add(key)
    return result


def peptide_cif(name, names, atoms, crosslink, disulfides, letter_codes=None):
    # AF3 template chain identity is independent of the target-chain ID.
    seq = "".join(BACK.get(n, (letter_codes or {}).get(n, "H" if n == "HIE" else "C" if n == "CYX" else "X")) for n in names)
    text = f"data_{name}\n_entry.id {name}\n_pdbx_audit_revision_history.revision_date 2026-11-23\n#\n"
    text += loop("_entity.", ["id", "type"], [["1", "polymer"]])
    text += loop("_entity_poly.", ["entity_id", "type", "pdbx_seq_one_letter_code", "pdbx_seq_one_letter_code_can", "pdbx_strand_id"], [["1", "polypeptide(L)", seq, seq, "A"]])
    text += loop("_struct_asym.", ["id", "entity_id"], [["A", "1"]])
    text += loop("_entity_poly_seq.", ["entity_id", "num", "mon_id", "hetero"], [["1", i, n, "n"] for i, n in enumerate(names, 1)])
    text += loop("_pdbx_poly_seq_scheme.", ["asym_id", "entity_id", "seq_id", "mon_id", "pdb_seq_num", "auth_seq_num", "pdb_mon_id", "auth_mon_id", "pdb_strand_id", "hetero"], [["A", "1", i, n, i, i, n, n, "A", "n"] for i, n in enumerate(names, 1)])
    text += loop("_chem_comp.", ["id", "type", "mon_nstd_parent_comp_id"], [[n, "D-peptide linking" if n.startswith("PR") or n in ("ORA", "ORB") else "L-peptide linking", "HIS" if n == "HIE" else "CYS" if n == "CYX" else "ARG" if n in ("ORA", "ORB") else "ALA" if n not in BACK else "?"] for n in sorted(set(names))])
    fields = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id", "label_asym_id", "label_entity_id", "label_seq_id", "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv", "auth_seq_id", "auth_comp_id", "auth_asym_id", "auth_atom_id", "pdbx_PDB_model_num"]
    text += loop("_atom_site.", fields, [["ATOM", i, a["element"], a["name"], ".", a["resname"], "A", "1", a["resi"], "?"] + [f"{v:.3f}" for v in a["xyz"]] + ["1.00", "0.00", a["resi"], a["resname"], "A", a["name"], "1"] for i, a in enumerate(atoms, 1)])
    i, j = crosslink["positions"]
    a, b = crosslink["atoms"]
    rows = [["bridge", "covale", "A", names[i-1], i, a, "A", names[j-1], j, b, "DOUB" if crosslink["bond_order"] == 2 else "SING"]]
    rows += [[f"ss{k}", "disulf", "A", names[i-1], i, "SG", "A", names[j-1], j, "SG", "SING"] for k, (i, j) in enumerate(disulfides, 1)]
    text += loop("_struct_conn.", ["id", "conn_type_id", "ptnr1_label_asym_id", "ptnr1_label_comp_id", "ptnr1_label_seq_id", "ptnr1_label_atom_id", "ptnr2_label_asym_id", "ptnr2_label_comp_id", "ptnr2_label_seq_id", "ptnr2_label_atom_id", "pdbx_value_order"], rows)
    return text


def assemble(config, template_pdb, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    p, options = config["peptide"], config["af3"]
    cid, names, x = p["chain_id"], p["residue_names"], p["crosslink"]
    graph = config.get("chemistry", {})
    atoms = read_peptide_pdb(template_pdb, names, config["template"].get("pdb_chain"), graph.get("pdb_aliases"), graph.get("cap_names", []))
    if graph:
        require({(a["resi"], a["name"], a["element"]) for a in atoms} == {(a["residue"], a["name"], a["element"]) for a in graph["atoms"]}, "Template heavy atoms differ from registered chemistry")
    xyz = {(a["resi"], a["name"]): a["xyz"] for a in atoms}
    ends = list(zip(x["positions"], x["atoms"]))
    require(all(k in xyz for k in ends), "Template bridge endpoint missing")
    distance = math.dist(*(xyz[k] for k in ends))
    require(1.0 < distance < 2.5, f"Template bridge distance outside input gate: {distance:.3f} A")
    cross = {"chainId1": cid, "residueIndex1": ends[0][0], "atomName1": ends[0][1], "chainId2": cid, "residueIndex2": ends[1][0], "atomName2": ends[1][1], "targetDistance": round(distance, 6), "bondType": "ALKENE_" + x["stereo"] if x["bond_order"] == 2 else "COVALENT_SINGLE", "bondOrder": x["bond_order"]}
    bonds = [[[cid, i, a], [cid, j, b]] for (i, a), (j, b) in [ends]]
    bonds += [[[cid, i, "SG"], [cid, j, "SG"]] for i, j in p["disulfides"]]
    if graph:
        for bond in graph["bonds"]:
            a, b = [graph["atoms"][i] for i in bond["atoms"]]
            if a["residue"] != b["residue"]:
                bonds.append([[cid, a["residue"], a["name"]], [cid, b["residue"], b["name"]]])
    seq = "".join(BACK.get(n, graph.get("one_letter_codes", {}).get(n, "H" if n == "HIE" else "C" if n == "CYX" else "X")) for n in names)
    msa = "".join(BACK.get(n, graph.get("one_letter_codes", {}).get(n, "X")) for n in names)
    modifications = [{"ptmType": n, "ptmPosition": i} for i, n in enumerate(names, 1) if n not in BACK]
    cif = peptide_cif(config["name"], names, atoms, x, p["disulfides"], graph.get("one_letter_codes"))
    protein = {"id": cid, "sequence": seq, "modifications": modifications, "unpairedMsa": ">query\n" + msa + "\n", "pairedMsa": "", "templates": [{"mmcif": cif, "queryIndices": list(range(len(names))), "templateIndices": list(range(len(names)))}] if config["template"]["use_af3_template"] else []}
    native = copy.deepcopy(options.get("context_input", {"sequences": []}))
    sequences = native["sequences"]
    replaced = False
    for index, item in enumerate(sequences):
        value = next(iter(item.values()))
        ids = [value["id"]] if isinstance(value["id"], str) else value["id"]
        if cid in ids:
            require("protein" in item and ids == [cid], "Guided peptide must have its own protein chain entry")
            expected = [AA.get(t, t) for t in value["sequence"]]
            for mod in value.get("modifications", []):
                expected[mod["ptmPosition"]-1] = mod["ptmType"]
            require(expected == names, "Context guided-chain identity differs from requested peptide")
            # Preserve supplied peptide MSA but replace template with the requested generated template.
            for key in ("unpairedMsa", "pairedMsa"):
                if value.get(key) is not None:
                    protein[key] = value[key]
            sequences[index] = {"protein": protein}
            replaced = True
    if not replaced:
        sequences.append({"protein": protein})
    ids = chain_ids(sequences)
    special = sorted(set(names) - set(BACK))
    packaged = ccd_blocks((ASSETS / "custom_components.cif").read_text(encoding="utf-8"))
    registered_ccd = ccd_blocks(graph.get("user_ccd_text", ""))
    available = {**packaged, **registered_ccd}
    require(set(special) <= set(available), "Missing peptide CCD definition")
    user_ccd = merge_ccd("\n".join(available[n] for n in special), native.get("userCCD", ""), options.get("user_ccd_text", ""))
    existing_extra = native.get("extraCovalentAtomPairs") or []
    for pair in existing_extra:
        require(cid not in (pair["chainId1"], pair["chainId2"]), "Context must not redeclare guided-peptide extra covalent links")
    raw = {"name": config["name"], "modelSeeds": options["seeds"], "sequences": sequences, "userCCD": user_ccd, "bondedAtomPairs": unique_bonds(bonds + (native.get("bondedAtomPairs") or [])), "extraCovalentAtomPairs": [cross] + existing_extra, "dialect": "alphafold3", "version": 4}
    reference = {"case": {"id": config["name"], "length": len(names), "bond_order": x["bond_order"], "EZ": x["stereo"], "endpoints": [{"position": r, "atom": a, "residue": names[r-1]} for r, a in ends]}, "guidance_chain": cid, "names": names, "residue_names": {cid: names}, "atoms": atoms, "crosslink": cross, "bondedAtomPairs": raw["bondedAtomPairs"]}
    write_json(output / "input.json", raw)
    write_json(output / "reference.json", reference)
    (output / "template.cif").write_text(cif, encoding="utf-8")
    (output / "userCCD.cif").write_text(user_ccd, encoding="utf-8")
    write_json(output / "provenance.json", {"template_pdb": str(Path(template_pdb).resolve()), "template_sha256": sha256(template_pdb), "guidance_chain": cid, "chain_order": ids, "seeds": options["seeds"], "input_sha256": sha256(output / "input.json"), "template_use": "full-length AF3 template plus local fragment guidance" if config["template"]["use_af3_template"] else "local fragment guidance only", "template_source": config["template"]["source"]})
    return output / "input.json"
