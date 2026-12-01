"""Fixed, versioned contract for the validated StaPep template procedure.

This module has no chemistry/ML imports.  It rejects drift before a GPU worker
starts and makes parameter bundles relocatable without weakening their hashes.
"""
from __future__ import annotations

import copy
import re
from pathlib import Path, PurePosixPath

from .chemistry import graph_hash
from .io import absolute, read_json, require, sha256
from .stereo_contract import validate_stereo_manifest
from .residue_contract import validate_residue_contract

BACKEND = "stapep_notebook"
PROTOCOL = "stapep_ff14sb_esmfold_1ns_v1"
PROTOCOL_ID = PROTOCOL
FIXED_SETTINGS = {
    "backend": BACKEND,
    "protocol": PROTOCOL,
    "initialization": "esmfold",
    "esm_device": "cpu",
    "platform": "CUDA",
    "steps": 500000,
    "timestep_fs": 2.0,
    "report_interval": 100,
    "random_seed": 0,
    "esmfold_parent_map": {},
}
# Six upstream files fetched and used by the validated five-case run, plus the
# residue dictionary imported by those files. Changing these means a new
# protocol version; re-signing a manifest cannot change this protocol's code.
UPSTREAM_PINS = {
    "molecular_dynamics.py": "100b22ac6af17500bf5733e5f8d147ffa35b5b7a5fb52c7e0c915dbd5bb2bafc",
    "structure.py": "e4a9a4357d493eb16d6f581b0f9d79a8cbf00ec702fd2b6552f15db63c9c75fe",
    "utils.py": "98fb87d4bfd2ae7fc47e06a904d959dd079bb62e2d0b4e779e26e58fb5042fd4",
    "esmfold.py": "979c755a5fb05505738980d34f856a2dc5653350650b139bc3109ff3ff9a16ec",
    "generate_template.py": "b8022e44b4964b366845c0c9a29612227b5e805a74c0ca863966e1e151d2ed8d",
    "generate_covalent_template.py": "7605fd9a1eae5234dc4d5081bb544d09b6bd9204dc63740908c8396bb6bfbd5f",
    "params.py": "789a877a23110e8063cdce136acabda9332cf1900116dc0d071b93e0d20a826a",
}
AA = dict(zip("ACDEFGHIKLMNPQRSTVWY", "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split()))
_SHA = re.compile(r"[0-9a-f]{64}")
_ALIAS = re.compile(r"[A-Z][A-Z0-9]{1,2}")
_ATOM = re.compile(r"[A-Za-z0-9][A-Za-z0-9'_*]{0,3}")
AMBER_BASE_FILES = (
    "dat/leap/cmd/leaprc.protein.ff14SB",
    "dat/leap/parm/parm10.dat",
    "dat/leap/parm/frcmod.ff14SB",
    "dat/leap/lib/amino12.lib",
    "dat/leap/lib/aminoct12.lib",
    "dat/leap/lib/aminont12.lib",
)


def normalize_template_settings(template, has_graph):
    """Fill fixed defaults; refuse an explicit request for any older method."""
    require(has_graph, "Strict StaPep generation requires a registered complete chemistry graph and an audited split-residue strict_manifest.json; legacy sequence-only generation is disabled")
    for key, expected in FIXED_SETTINGS.items():
        if key not in template:
            template[key] = copy.deepcopy(expected)
        require(template[key] == expected and (type(template[key]) is type(expected) or key == "timestep_fs" and type(template[key]) in (int, float)),
                f"template.{key} must be {expected!r} for {PROTOCOL}; legacy/fallback template generation is disabled")
    return template


def validate_template_settings(settings):
    for key, expected in FIXED_SETTINGS.items():
        require(key in settings and settings[key] == expected and (type(settings[key]) is type(expected) or key == "timestep_fs" and type(settings[key]) in (int, float)),
                f"template.{key} must be {expected!r} for {PROTOCOL}")


def _source_manifest(manifest):
    declared = manifest.get("upstream_files")
    require(isinstance(declared, dict), "strict_manifest.upstream_files is required")
    for name, expected in UPSTREAM_PINS.items():
        require(declared.get(name) == expected, f"Protocol-pinned upstream source differs: {name}")
    for name, digest in declared.items():
        require(isinstance(name, str) and name and "\\" not in name, "Invalid upstream source path")
        path = PurePosixPath(name)
        require(not path.is_absolute() and ".." not in path.parts and path.suffix == ".py", "upstream_files must name relative Python files inside the stapep package")
        require(isinstance(digest, str) and _SHA.fullmatch(digest), f"Invalid upstream source SHA256: {name}")
    return declared


def validate_manifest_semantics(config, manifest):
    """Validate chemical identities and explicit connection declarations only.

    Physical parameter and three-dimensional checks additionally run in the
    heavy backend.  This check never infers a terminal cap from missing atoms.
    """
    graph = config.get("chemistry")
    require(isinstance(graph, dict), "Strict manifest needs a registered complete chemistry graph")
    require(type(manifest.get("schema_version")) is int and manifest["schema_version"] in (1, 2), "Unsupported strict_manifest schema_version")
    require(manifest.get("protocol") == PROTOCOL, "Strict manifest protocol differs from the fixed template protocol")
    require(manifest.get("chemical_graph_sha256") == graph_hash(graph), "Strict manifest chemical_graph_sha256 does not match the requested chemistry")
    crosslink = config["peptide"]["crosslink"]
    require(manifest.get("crosslink") == crosslink, "Strict manifest crosslink, including E/Z stereo, differs from the requested chemistry")
    registered_staple = graph.get("staple", {})
    require(registered_staple.get("positions") == crosslink["positions"] and registered_staple.get("atoms") == crosslink["atoms"] and registered_staple.get("order") == crosslink["bond_order"] and registered_staple.get("stereo") == crosslink["stereo"], "Registered graph staple and requested E/Z stereo differ")
    validate_stereo_manifest(graph, manifest, crosslink)
    require(manifest.get("forcefield") == "ff14SB" and manifest.get("parameterization") == "split_residue", "Strict template requires ff14SB with split_residue parameterization; whole-peptide GAFF is not accepted")
    require(manifest.get("cap_leap_lines", []) == [], "Arbitrary cap_leap_lines are not allowed in the fixed protocol")
    require(type(manifest.get("expected_net_charge")) is int and manifest["expected_net_charge"] == graph["net_charge"], "Strict manifest net charge differs from the registered graph")
    _source_manifest(manifest)
    residues = graph["residues"]
    sequence = manifest.get("sequence")
    require(isinstance(sequence, str) and sequence, "strict_manifest.sequence is required")
    tokens = sequence.split("-")
    require(len(tokens) == len(residues) and all(tokens), "Strict manifest sequence must use one hyphen-separated token per registered residue, including caps")
    additional = manifest.get("additional_residues")
    require(isinstance(additional, dict), "strict_manifest.additional_residues must be an object")
    validate_residue_contract(graph, manifest)
    for alias, pair in additional.items():
        require(isinstance(alias, str) and _ALIAS.fullmatch(alias) and "X" not in alias and alias not in {"ACE", "NHE", "NME", "NH2"}, f"Unsafe or ambiguous additional-residue alias: {alias!r}; avoid X and cap names")
        require(isinstance(pair, list) and len(pair) == 2 and all(isinstance(p, str) and p for p in pair), f"Additional residue {alias} requires [prepin, frcmod]")
    # The upstream regex uses insertion order, so prefix aliases would split
    # one residue into several tokens. Require unambiguous aliases instead.
    for alias in additional:
        require(not any(other != alias and alias.startswith(other) for other in additional), f"Overlapping additional-residue aliases: {alias}")
    aliases = manifest.get("residue_aliases", {})
    require(isinstance(aliases, dict) and all(isinstance(a, str) and isinstance(b, str) for a, b in aliases.items()), "Invalid residue_aliases")
    native = manifest.get("amber_residue_names")
    require(isinstance(native, list) and len(native) == len(residues) and all(isinstance(n, str) and re.fullmatch(r"[A-Z][A-Z0-9]{0,2}", n) for n in native), "Exact per-residue amber_residue_names are required")
    for i, (token, residue, amber) in enumerate(zip(tokens, residues, native), 1):
        ccd = residue["ccd"]
        if ccd == "ACE":
            require(i == 1 and token == "Ac" and amber == "ACE", "ACE cap must exactly match the graph and the N terminus")
        elif ccd in {"NH2CAP", "NH2"}:
            require(i == len(residues) and token == "NH2" and amber == "NHE" and manifest.get("terminal_amide_resname") == "NHE", "NH2 cap must be preserved as terminal Amber NHE, never NME")
        else:
            require(token not in {"Ac", "ACE", "NH2", "NME", "NHE"} and amber not in {"ACE", "NME", "NHE"}, "Manifest introduces or changes a terminal cap absent from the graph")
            require(token in AA or token in additional, f"Unsupported upstream sequence token: {token}")
            target = AA[token] if token in AA else aliases.get(token, token)
            require(target == ccd, f"Manifest sequence identity differs at residue {i}: {token} -> {target}, expected {ccd}")
            native_ccd = aliases.get(amber, amber)
            if amber in {"HID", "HIE", "HIP"}:
                native_ccd = "HIS"
            elif amber == "CYX":
                native_ccd = "CYS"
            require(native_ccd == ccd, f"Amber residue identity differs from graph at residue {i}")
            require(ccd != "HIS" or amber in {"HID", "HIE", "HIP"}, "Histidine protonation must be explicit (HID/HIE/HIP), not generic HIS")
    if residues[-1]["ccd"] not in {"NH2CAP", "NH2"}:
        require(manifest.get("terminal_amide_resname") in (None, ""), "Manifest declares an NH2 cap absent from the registered graph")
    if "residue_pdb_names" in manifest:
        require(manifest["residue_pdb_names"] == [r["pdb_name"] for r in residues], "Manifest PDB residue aliases differ from the registered graph")
    expected = {(a["residue"], a["name"]): a["index"] for a in graph["atoms"]}
    names = manifest.get("atom_name_map")
    require(isinstance(names, dict), "strict_manifest.atom_name_map is required")
    atom_map = {}
    for key, value in names.items():
        require(isinstance(key, str) and ":" in key and isinstance(value, str), "Invalid atom_name_map entry")
        number, name = key.split(":", 1)
        require(number.isdigit() and str(int(number)) == number and 1 <= int(number) <= len(residues) and _ATOM.fullmatch(name) and _ATOM.fullmatch(value), "Invalid atom_name_map atom identity")
        target = (int(number), value)
        require(target in expected, f"Mapped atom absent from registered graph: {target}")
        atom_map[(int(number), name)] = expected[target]
    require(len(atom_map) == len(expected) and set(atom_map.values()) == set(expected.values()), "atom_name_map must cover each registered heavy atom exactly once")
    rows = manifest.get("covalent_info")
    require(isinstance(rows, list), "strict_manifest.covalent_info must be a list")
    observed = set()
    for row in rows:
        require(isinstance(row, dict), "Invalid covalent_info row")
        keys = []
        for n in (1, 2):
            res, atom = row.get(f"Res{n}"), row.get(f"Atom{n}")
            require(type(res) is int and 1 <= res <= len(residues) and isinstance(atom, str) and re.fullmatch(r"[A-Za-z0-9]+", atom), "Invalid LEaP covalent atom selector")
            require((res, atom) in atom_map, "Covalent atom selector is not mapped to the registered graph")
            keys.append(atom_map[(res, atom)])
        order = row.get("nBonds")
        require(type(order) is int and order in (1, 2), "Explicit covalent bond order must be 1 or 2")
        require(isinstance(row.get("Frcmod"), str) and row["Frcmod"], "Each covalent row requires its audited Frcmod")
        bond = (tuple(sorted(keys)), order)
        require(keys[0] != keys[1] and bond not in observed, "Duplicate or self covalent bond")
        observed.add(bond)
    explicit = {(tuple(sorted(b["atoms"])), b["order"]) for b in graph["bonds"] if b["kind"] != "polymer" and graph["atoms"][b["atoms"][0]]["residue"] != graph["atoms"][b["atoms"][1]]["residue"]}
    require(observed == explicit, "covalent_info differs from the registered non-polymer connections or bond orders")
    return manifest


def load_strict_manifest(config, directory):
    """Return a validated copy with parameter paths resolved to absolute paths."""
    path = Path(directory).resolve() / "strict_manifest.json"
    require(path.is_file(), "Missing strict_manifest.json; register audited split-residue parameters instead of whole-peptide GAFF assets")
    manifest = read_json(path)
    validate_manifest_semantics(config, manifest)
    declared = manifest.get("files")
    require(isinstance(declared, dict) and declared, "strict_manifest.files must contain parameter file SHA256 hashes")
    resolved = {}
    for name, expected in declared.items():
        require(isinstance(name, str) and name and isinstance(expected, str) and _SHA.fullmatch(expected), "Invalid parameter path or SHA256 in strict_manifest.files")
        target = absolute(name, path.parent)
        require(target not in resolved, "Duplicate resolved parameter file in strict_manifest.files")
        require(Path(target).is_file() and sha256(target) == expected, f"Strict parameter file missing or SHA256 mismatch: {name}")
        resolved[target] = expected
    result = copy.deepcopy(manifest)
    assets = []
    for alias, pair in result["additional_residues"].items():
        result["additional_residues"][alias] = [absolute(name, path.parent) for name in pair]
        assets.extend(result["additional_residues"][alias])
    for row in result["covalent_info"]:
        row["Frcmod"] = absolute(row["Frcmod"], path.parent)
        assets.append(row["Frcmod"])
    require(all(name in resolved for name in assets), "Every PREPIN/FRCMOD used by the template must be covered by strict_manifest.files")
    result["files"] = resolved
    result["manifest_path"] = str(path)
    result["manifest_sha256"] = sha256(path)
    return result


def verify_upstream_source(package_root, manifest):
    """Verify the actual imported package against the protocol's pinned code."""
    root = Path(package_root).resolve()
    files = {}
    for name, digest in _source_manifest(manifest).items():
        path = root / name
        require(path.is_file() and sha256(path) == digest, f"StaPep source does not match fixed protocol: {path}")
        files[str(path)] = digest
    return files


def validate_strict_source(runtime, manifest):
    paths = runtime.get("stapep_module_paths", [])
    roots = [Path(p) / "stapep" for p in paths if (Path(p) / "stapep/__init__.py").is_file()]
    require(roots, "Fixed template protocol requires runtime.stapep_module_paths pointing to the pinned StaPep package")
    return verify_upstream_source(roots[0], manifest)


def amber_parameter_files(amberhome):
    """Capture the canonical force field actually used, including on resume."""
    require(amberhome, "Fixed template protocol requires runtime.amberhome")
    root = Path(amberhome).resolve()
    files = {}
    for name in AMBER_BASE_FILES:
        path = root / name
        require(path.is_file(), f"Required ff14SB source file missing: {path}")
        files[str(path)] = sha256(path)
    return files


def strict_external_files(config, runtime):
    directory = runtime.get("graph_parameters_dir")
    require(directory, "Strict template generation requires runtime.graph_parameters_dir with strict_manifest.json")
    manifest = load_strict_manifest(config, directory)
    files = {manifest["manifest_path"]: manifest["manifest_sha256"], **manifest["files"]}
    files.update(validate_strict_source(runtime, manifest))
    files.update(amber_parameter_files(runtime.get("amberhome")))
    return files
