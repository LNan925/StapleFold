from __future__ import annotations

import copy
import math
import re
from pathlib import Path

from .io import absolute, chain_ids, read_json, require

AA = dict(zip("ACDEFGHIKLMNPQRSTVWY", "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split()))
BACK = {v: k for k, v in AA.items()}
MODIFIED = {"R3": "PR3", "R5": "PR5", "R8": "PR8", "S3": "PS3", "S5": "PS5", "S8": "PS8", "ORA": "ORA", "ORB": "ORB"}
ASSETS = Path(__file__).resolve().parent / "assets"
BUCKETS = [256, 512, 768, 1024, 1280, 1536, 2048, 2560, 3072, 4096]


def positive_int(value, label, minimum=1):
    require(type(value) is int and value >= minimum, f"{label} must be an integer >= {minimum}")
    return value


def materialize_native(data, base):
    """Inline AF3 path fields before relocating a native input into a run directory."""
    if isinstance(data, list):
        return [materialize_native(x, base) for x in data]
    if not isinstance(data, dict):
        return data
    result = {}
    for key, value in data.items():
        replacements = {"userCCDPath": "userCCD", "mmcifPath": "mmcif", "unpairedMsaPath": "unpairedMsa", "pairedMsaPath": "pairedMsa"}
        if key in replacements:
            require(replacements[key] not in data, f"Both {key} and {replacements[key]} supplied")
            result[replacements[key]] = Path(absolute(value, base)).read_text(encoding="utf-8")
        else:
            result[key] = materialize_native(value, base)
    return result


def load_config(path):
    path = Path(path).resolve()
    return normalize_config(read_json(path), path.parent)


def normalize_config(raw, base):
    c = copy.deepcopy(raw)
    def allowed(value, keys, label):
        require(isinstance(value, dict), f"{label} must be an object")
        require(not (set(value) - set(keys)), f"Unknown {label} fields: {sorted(set(value)-set(keys))}")
    allowed(c, ("schema_version", "name", "peptide", "template", "af3", "guidance", "chemistry"), "config")
    if isinstance(c.get("chemistry"), str):
        c["chemistry"] = read_json(absolute(c["chemistry"], base))
    graph = c.get("chemistry")
    require(c.get("schema_version", 1) == 1, "Unsupported schema_version")
    require(isinstance(c.get("name"), str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", c["name"]), "name must be a safe case identifier")
    p = c["peptide"]
    allowed(p, ("chain_id", "tokens", "sequence", "crosslink", "disulfides", "residue_names"), "peptide")
    cid = p.get("chain_id", "A")
    require(isinstance(cid, str) and re.fullmatch("[A-Z]+", cid), "peptide.chain_id must contain uppercase letters")
    tokens = p.get("tokens")
    if tokens is None:
        seq = p.get("sequence", "")
        require(isinstance(seq, str) and seq, "Provide peptide.tokens or peptide.sequence")
        tokens = seq.split("-") if "-" in seq else list(seq)
    require(isinstance(tokens, list) and len(tokens) >= 3, "peptide.tokens must be a list of at least three residues")
    require(all(isinstance(t, str) for t in tokens), "Each peptide token must be a string")
    inverse = {v: k for k, v in MODIFIED.items()}
    tokens = [inverse.get(t, BACK.get(t, t)) for t in tokens]
    registered = {r["ccd"] for r in graph["residues"]} if graph else set()
    require(all(t in AA or t in MODIFIED or t in registered for t in tokens), "Residue is not built in and has no registered complete chemical graph")
    x = p["crosslink"]
    allowed(x, ("positions", "atoms", "bond_order", "stereo"), "peptide.crosslink")
    sites, atoms, order = x["positions"], x["atoms"], x["bond_order"]
    require(isinstance(sites, list) and len(sites) == 2 and all(type(n) is int and 1 < n < len(tokens) for n in sites) and sites[0] < sites[1], "crosslink.positions must be two increasing, internal 1-based positions")
    require(isinstance(atoms, list) and len(atoms) == 2 and all(isinstance(a, str) and re.fullmatch("[A-Za-z0-9]+", a) for a in atoms), "crosslink.atoms must contain two atom names")
    require(type(order) is int and order in (1, 2), "crosslink.bond_order must be 1 or 2")
    stereo = x.get("stereo")
    require((order == 2 and stereo in ("E", "Z")) or (order == 1 and stereo is None), "Specify E/Z for a double bond and null for a single bond")
    endpoint_tokens = [tokens[i - 1] for i in sites]
    if graph:
        pass  # The complete graph is checked below, including the exact bridge.
    elif order == 2:
        require(all(t in MODIFIED and t not in ("ORA", "ORB") for t in endpoint_tokens) and atoms == ["C2", "C2"], "Double bridge requires two supported hydrocarbon residues at C2")
    else:
        require(endpoint_tokens == ["ORA", "ORB"] and atoms == ["C9", "C2"], "Current single-bridge chemistry is ORA C9 to ORB C2")
    if not graph:
        require({i for i, t in enumerate(tokens, 1) if t in MODIFIED} == set(sites), "This version supports exactly one bridge and no unpaired modified residues")
    disulfides = p.get("disulfides", [])
    require(isinstance(disulfides, list), "peptide.disulfides must be a list")
    used = set()
    for pair in disulfides:
        require(isinstance(pair, list) and len(pair) == 2 and pair[0] != pair[1], "Invalid disulfide pair")
        for pos in pair:
            require(type(pos) is int and 1 <= pos <= len(tokens) and tokens[pos - 1] == "C" and pos not in used, "Disulfide sites must be unique cysteines")
            used.add(pos)
    names = [MODIFIED.get(t, AA.get(t, t)) for t in tokens]
    if not graph:
        names = ["HIE" if n == "HIS" else "CYX" if i in used else n for i, n in enumerate(names, 1)]
    c["peptide"] = {"chain_id": cid, "tokens": tokens, "crosslink": {"positions": sites, "atoms": atoms, "bond_order": order, "stereo": stereo}, "disulfides": disulfides, "residue_names": names}
    if graph:
        from .chemistry import validate_graph
        validate_graph(graph, names, c["peptide"]["crosslink"])
    template = c.setdefault("template", {})
    allowed(template, ("source", "pdb", "pdb_chain", "provenance", "initialization", "steps", "report_interval", "platform", "esm_device", "random_seed", "use_af3_template", "expected_charge", "backend", "timestep_fs", "esmfold_parent_map", "temporal_bond_policy"), "template")
    template.setdefault("backend", "molecular_graph" if graph else "legacy")
    require(template["backend"] == ("molecular_graph" if graph else "legacy"), "Template backend must match the registered chemistry")
    template.setdefault("source", "stapep")
    require(template["source"] in ("stapep", "existing"), "template.source must be stapep or existing")
    if template["source"] == "existing":
        require("pdb" in template, "Existing template requires template.pdb")
        template["pdb"] = absolute(template["pdb"], base)
        require(bool(template.get("provenance")), "Existing template requires an explicit provenance description")
    parent_map = template.setdefault("esmfold_parent_map", {})
    require(isinstance(parent_map, dict) and all(isinstance(k, str) and isinstance(v, str) and len(v) == 1 and v in AA for k, v in parent_map.items()), "Invalid template.esmfold_parent_map")
    template.setdefault("initialization", "esmfold")
    require(template["initialization"] in ("esmfold", "sequence"), "template.initialization must be esmfold or sequence")
    if parent_map:
        require(template["source"] == "stapep" and template["backend"] == "molecular_graph" and template["initialization"] == "esmfold", "Nonempty template.esmfold_parent_map requires a generated molecular_graph template with ESMFold initialization")
        parent_residues = {r["ccd"] for r in graph["residues"] if r["ccd"] not in graph["cap_names"]}
        require(set(parent_map) <= parent_residues, f"template.esmfold_parent_map contains absent or cap CCD keys: {sorted(set(parent_map) - parent_residues)}")
    template.setdefault("timestep_fs", 2.0)
    require(type(template["timestep_fs"]) in (int, float) and 0 < template["timestep_fs"] <= 2 and math.isfinite(template["timestep_fs"]), "template.timestep_fs must be finite and in (0,2]")
    require(template["backend"] == "molecular_graph" or template["timestep_fs"] == 2, "Non-default timestep requires molecular_graph backend")
    template.setdefault("temporal_bond_policy", "strict")
    require(template["temporal_bond_policy"] in ("strict", "thermal"), "template.temporal_bond_policy must be strict or thermal")
    template.setdefault("steps", 500000)
    template.setdefault("report_interval", 100)
    steps = positive_int(template["steps"], "template.steps")
    interval = positive_int(template["report_interval"], "template.report_interval")
    require(steps % interval == 0 and steps // interval >= 100, "MD steps must be divisible by report_interval and store at least 100 frames")
    template.setdefault("platform", "CUDA")
    require(template["platform"] in ("CUDA", "CPU", "Reference"), "Invalid OpenMM platform")
    template.setdefault("esm_device", "cuda" if template["platform"] == "CUDA" else "cpu")
    require(template["esm_device"] in ("cuda", "cpu"), "Invalid ESMFold device")
    template.setdefault("random_seed", 20261123)
    positive_int(template["random_seed"], "template.random_seed")
    require(template["random_seed"] < 2**31-1, "template.random_seed must fit OpenMM's signed integer seed")
    template.setdefault("use_af3_template", True)
    require(type(template["use_af3_template"]) is bool, "use_af3_template must be boolean")
    af3 = c.setdefault("af3", {})
    allowed(af3, ("seeds", "num_samples", "num_recycles", "buckets", "context_input", "user_ccd", "user_ccd_text"), "af3")
    af3.setdefault("seeds", [1, 2])
    seeds = af3["seeds"]
    require(isinstance(seeds, list) and seeds and all(type(s) is int and 0 <= s < 2**32 for s in seeds) and len(set(seeds)) == len(seeds), "af3.seeds must be distinct uint32 integers")
    for key, default in (("num_samples", 5), ("num_recycles", 10)):
        af3.setdefault(key, default)
        positive_int(af3[key], "af3." + key)
    af3.setdefault("buckets", BUCKETS.copy())
    buckets = af3["buckets"]
    require(isinstance(buckets, list) and buckets and all(type(b) is int and b > 0 for b in buckets) and buckets == sorted(set(buckets)), "af3.buckets must be strictly increasing positive integers")
    if "context_input" in af3:
        context = af3["context_input"]
        if isinstance(context, str):
            context_path = Path(absolute(context, base))
            context = materialize_native(read_json(context_path), context_path.parent)
        else:
            context = materialize_native(context, base)
        require(isinstance(context, dict) and isinstance(context.get("sequences"), list), "context_input must contain AF3 sequences")
        chain_ids(context["sequences"])
        af3["context_input"] = context
    if "user_ccd" in af3:
        af3["user_ccd_text"] = Path(absolute(af3.pop("user_ccd"), base)).read_text(encoding="utf-8")
    guidance = c.setdefault("guidance", {})
    allowed(guidance, ("enabled", "root_repeat", "middle_repeat", "endpoint_weight", "beta_max", "late_window_start", "max_step"), "guidance")
    guidance.setdefault("enabled", True)
    require(type(guidance["enabled"]) is bool, "guidance.enabled must be boolean")
    for key, default in (("root_repeat", 6), ("middle_repeat", 1)):
        guidance.setdefault(key, default)
        positive_int(guidance[key], "guidance." + key)
    for key, default in (("endpoint_weight", 2.0), ("beta_max", 0.4), ("late_window_start", 0.4), ("max_step", 1.0)):
        guidance.setdefault(key, default)
        value = guidance[key]
        require(type(value) in (int, float) and math.isfinite(value) and value > 0, "Invalid guidance." + key)
    require(guidance["beta_max"] <= 1 and guidance["late_window_start"] < 1, "Guidance beta/window out of range")
    return c


def load_runtime(path):
    if path is None:
        return {}
    path = Path(path).resolve()
    r = read_json(path)
    require(not (set(r) - {"stapep_python", "af3_python", "af3_runner", "model_dir", "parameters_dir", "graph_parameters_dir", "esmfold_model", "amberhome", "environment", "stapep_environment", "af3_environment", "stapep_module_paths", "data_pipeline"}), "Unknown runtime configuration fields")
    for key in ("stapep_python", "af3_python", "af3_runner", "model_dir", "parameters_dir", "graph_parameters_dir", "esmfold_model", "amberhome"):
        if key in r:
            r[key] = absolute(r[key], path.parent)
    for name in ("environment", "stapep_environment", "af3_environment"):
        require(isinstance(r.get(name, {}), dict), f"runtime.{name} must be a dictionary")
    if "stapep_module_paths" in r:
        require(isinstance(r["stapep_module_paths"], list), "stapep_module_paths must be a list")
        r["stapep_module_paths"] = [absolute(p, path.parent) for p in r["stapep_module_paths"]]
    return r


def template_case(config):
    p = config["peptide"]
    x = p["crosslink"]
    result = {"case_id": config["name"], "tokens": p["tokens"], "sequence": "-".join(p["tokens"]), "length": len(p["tokens"]), "sites": x["positions"], "endpoint_atoms": x["atoms"], "bond_order": x["bond_order"], "declared_EZ": x["stereo"], "source_disulfides": p["disulfides"], "group": "G0" if x["bond_order"] == 1 else "hydrocarbon"}
    if "expected_charge" in config.get("template", {}):
        result["expected_peptide_charge"] = config["template"]["expected_charge"]
    return result
