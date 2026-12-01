"""Sequence-only StaPep/OpenMM template using a registered complete Amber graph.

For chemistry not covered by the original split-residue ff14SB templates, the
parameter assets are prepared and audited separately. This backend explicitly
records their force field and never reads bound target/peptide coordinates.
"""
from __future__ import annotations

import gc
from pathlib import Path

from staplefold.chemistry import graph_hash
from staplefold.io import read_json, require, sha256, write_json


def kabsch(source, target):
    import numpy as np
    sc, tc = source.mean(0), target.mean(0)
    u, _, vt = np.linalg.svd((source-sc).T @ (target-tc))
    rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
    return rot, sc, tc


def parent_sequence(spec, parent_map=None):
    """Return the uncapped initializer sequence without changing graph identity."""
    caps = set(spec["cap_names"])
    letters = dict(spec["one_letter_codes"])
    letters.update(parent_map or {})
    residues = [r for r in spec["residues"] if r["ccd"] not in caps]
    require(bool(residues), "Initializer needs at least one uncapped residue")
    require(all(r["ccd"] in letters for r in residues), "Missing initializer parent letter for registered CCD")
    return "".join(letters[r["ccd"]] for r in residues)


def sequence_positions(spec, params, out, settings):
    import numpy as np
    from rdkit import Chem
    from .template import setup_esm
    caps = set(spec["cap_names"])
    residues = [r for r in spec["residues"] if r["ccd"] not in caps]
    parent_map = settings.get("esmfold_parent_map", {}) if settings["initialization"] == "esmfold" else {}
    sequence = parent_sequence(spec, parent_map)
    if settings["initialization"] == "esmfold":
        require(set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY"), "ESMFold initialization needs canonical parent letters")
    if settings["initialization"] == "esmfold":
        esm, model = setup_esm(settings["esmfold_model"], out, settings["esm_device"])
        text = esm.predict_pdb(sequence)
        backbone = {}
        for line in text.splitlines():
            if line.startswith("ATOM  "):
                backbone[int(line[22:26]), line[12:16].strip()] = np.asarray([float(line[i:i+8]) for i in (30, 38, 46)])
        esm.predict_pdb = None
        del model
        gc.collect()
        import torch
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        coords = np.zeros((len(spec["atoms"]), 3))
        for seq_index, residue in enumerate(residues, 1):
            rows = [spec["atoms"][i] for i in residue["atoms"]]
            byname = {a["name"]: a for a in rows}
            ideal = np.asarray([byname[a]["ideal"] for a in ("N", "CA", "C")])
            current = np.asarray([backbone[seq_index, a] for a in ("N", "CA", "C")])
            rot, sc, tc = kabsch(ideal, current)
            for atom in rows:
                coords[atom["index"]] = (np.asarray(atom["ideal"])-sc) @ rot + tc
            for name in ("N", "CA", "C", "O"):
                coords[byname[name]["index"]] = backbone[seq_index, name]
        def unit(x):
            return x / np.linalg.norm(x)
        # Cap geometry is constructed in terminal backbone frames and relaxed.
        first = {a["name"]: a["index"] for a in spec["atoms"] if a["residue"] == residues[0]["position"]}
        n, ca, c = (coords[first[a]] for a in ("N", "CA", "C"))
        u = unit(ca-n); normal = unit(np.cross(ca-n, c-ca)); side = unit(np.cross(normal, u))
        ace_c = n + 1.33 * (-0.5*u + 0.8660254*side)
        ace = {a["name"]: a["index"] for a in spec["atoms"] if a["residue"] == 1}
        require(spec["residues"][0]["ccd"] == "ACE" and set(ace) == {"CH3", "C", "O"}, "Current graph cap builder requires ACE")
        coords[ace["C"]] = ace_c
        axis = unit(n-ace_c)
        inplane = unit((ca-n) - np.dot(ca-n, axis)*axis)
        coords[ace["O"]] = ace_c + 1.23 * (-0.5*axis + 0.8660254*inplane)
        coords[ace["CH3"]] = ace_c + 1.50 * (-0.5*axis - 0.8660254*inplane)
        last = {a["name"]: a["index"] for a in spec["atoms"] if a["residue"] == residues[-1]["position"]}
        n, ca, c, o = (coords[last[a]] for a in ("N", "CA", "C", "O"))
        cap = [a for a in spec["atoms"] if a["residue"] == len(spec["residues"])]
        require(len(cap) == 1 and cap[0]["name"] == "N", "Current graph cap builder requires a terminal CONH2 group")
        coords[cap[0]["index"]] = c + 1.33*unit(-unit(ca-c)-unit(o-c))
        initial = Chem.RemoveHs(Chem.MolFromMolFile(str(params / "sequence_built.sdf"), removeHs=False))
        require(initial.GetNumAtoms() == len(coords), "Registered SDF heavy atom count mismatch")
        for i, xyz in enumerate(coords):
            initial.GetConformer().SetAtomPosition(i, xyz)
        mol = Chem.AddHs(initial, addCoords=True)
        require(mol.GetNumAtoms() == len(read_json(params / "atom_mapping.json")), "Hydrogen reconstruction count changed")
        result = np.asarray(mol.GetConformer().GetPositions())
    else:
        mol = Chem.MolFromMolFile(str(params / "sequence_built.sdf"), removeHs=False)
        result = np.asarray(mol.GetConformer().GetPositions())
    write_json(out / "initialization.json", {"method": settings["initialization"], "parent_sequence": sequence, "source_coordinates": "ESMFold backbone and CCD ideal monomers" if settings["initialization"] == "esmfold" else "registered sequence-only RDKit geometry", "bound_structure_coordinates_used": False, "initializer_only_parent_map": parent_map})
    return result


def peptide_bond_definitions(spec):
    """Identify backbone amides and chemical permission for a cis basin.

    N-substituted (tertiary) amides, including X-Pro, can be cis. This is
    chemical permission, not a claim about the experimentally bound state.
    """
    lookup = {(a["residue"], a["name"]): a["index"] for a in spec["atoms"]}
    neighbors = {a["index"]: set() for a in spec["atoms"]}
    for b in spec["bonds"]:
        i, j = b["atoms"]
        neighbors[i].add(j)
        neighbors[j].add(i)
    result = []
    for r in range(1, len(spec["residues"])):
        keys = [(r, "CA"), (r, "C"), (r+1, "N"), (r+1, "CA")]
        if not all(k in lookup for k in keys):
            continue
        ids = [lookup[k] for k in keys]
        if ids[2] not in neighbors[ids[1]]:
            continue
        n_substituents = neighbors[ids[2]] - {ids[1], ids[3]}
        result.append({"positions": [r, r+1], "indices": ids,
                       "cis_allowed": bool(n_substituents),
                       "amide_class": "tertiary" if n_substituents else "secondary"})
    return result


def peptide_omega_metrics(coords, spec):
    import numpy as np
    from .template import dihedral
    xyz = np.asarray(coords, dtype=float)
    if xyz.ndim == 2:
        xyz = xyz[None]
    require(xyz.ndim == 3 and xyz.shape[-1] == 3 and xyz.shape[0] > 0
            and xyz.shape[1] >= len(spec["atoms"]), "Invalid peptide omega coordinate shape")
    require(np.isfinite(xyz).all(), "Nonfinite peptide omega coordinates")
    details, cis_count, unexpected, max_dev = [], 0, 0, 0.0
    hold_reasons, secondary_max_dev, planarity_max_dev = [], 0.0, 0.0
    for bond in peptide_bond_definitions(spec):
        p = xyz[:, bond["indices"]]
        central = p[:, 2] - p[:, 1]
        require(np.all(np.linalg.norm(np.cross(p[:, 0]-p[:, 1], central), axis=1) > 1e-8)
                and np.all(np.linalg.norm(np.cross(central, p[:, 3]-p[:, 2]), axis=1) > 1e-8),
                "Undefined peptide omega: degenerate backbone coordinates")
        values = dihedral(xyz, bond["indices"])
        require(np.isfinite(values).all(), "Nonfinite peptide omega angle")
        mask = abs(values) < 90
        cis = int(mask.sum())
        deep_cis = int((abs(values) < 45).sum())
        longest = current = 0
        for hit in mask:
            current = current + 1 if hit else 0
            longest = max(longest, current)
        if not bond["cis_allowed"]:
            secondary_max_dev = max(secondary_max_dev, float((180-abs(values)).max()))
            if deep_cis or float(mask.mean()) > .01 or longest > 5:
                hold_reasons.append({"positions": bond["positions"], "deep_cis_frames": deep_cis,
                                     "cis_fraction": float(mask.mean()), "longest_cis_alert": longest})
        cis_count += cis
        unexpected += 0 if bond["cis_allowed"] else cis
        max_dev = max(max_dev, float((180-abs(values)).max()))
        planarity_max_dev = max(planarity_max_dev, float(np.minimum(abs(values), 180-abs(values)).max()))
        details.append(dict(bond, cis_frames=cis, deep_cis_frames=deep_cis, cis_fraction=float(mask.mean()), longest_cis_alert=longest,
                            first_omega_deg=float(values[0]), last_omega_deg=float(values[-1])))
    return {"cis_peptide_events": cis_count,
            "unexpected_cis_peptide_events": unexpected,
            "unexpected_cis_hold_reasons": hold_reasons,
            "secondary_trans_max_deviation_deg": secondary_max_dev,
            "amide_planarity_max_deviation_deg": planarity_max_dev,
            "trans_max_deviation_deg": max_dev,
            "bonds_checked": len(details), "frames_checked": len(xyz),
            "policy": "Secondary backbone amides trans; tertiary amides permit cis or trans; no bound-state assignment inferred",
            "bonds": details}


def validate_final_peptide_omega(metrics):
    require(metrics["secondary_trans_max_deviation_deg"] <= 45,
            "Final minimized secondary peptide amide is not planar-trans within 45 degrees")
    require(metrics["amide_planarity_max_deviation_deg"] <= 45,
            "Final minimized peptide amide is not planar-cis or planar-trans within 45 degrees")


def staple_geometry(spec, crosslink=None):
    """Read stereo only from the audited staple bond, with ordered neighbors."""
    bonds = [b for b in spec["bonds"] if b["kind"] == "staple"]
    require(len(bonds) == 1, "Registered graph requires exactly one staple bond")
    bridge = bonds[0]
    result = {"endpoint_indices": list(bridge["atoms"]), "expected_alkene_EZ": None}
    if bridge["order"] != 2:
        return result
    stereo = bridge.get("stereo")
    neighbors = bridge.get("stereo_neighbors")
    require(stereo in ("E", "Z"), "Registered double staple bond needs audited E/Z stereo")
    require(isinstance(neighbors, (list, tuple)) and len(neighbors) == 2
            and all(type(i) is int and 0 <= i < len(spec["atoms"]) for i in neighbors),
            "Registered double staple bond needs two valid stereo_neighbors")
    e1, e2 = bridge["atoms"]
    n1, n2 = neighbors
    require(len({n1, e1, e2, n2}) == 4, "Double staple stereo atoms must be distinct")
    pairs = {frozenset(b["atoms"]) for b in spec["bonds"]}
    require(frozenset((n1, e1)) in pairs and frozenset((e2, n2)) in pairs,
            "Double staple stereo_neighbors must follow staple endpoint order and adjacency")
    if crosslink is not None:
        require(crosslink.get("stereo") == stereo, "Audited double staple stereo differs from requested crosslink")
    result.update(alkene_torsion=[n1, e1, e2, n2], expected_alkene_EZ=stereo)
    return result


def geometry_spec(top, spec, parameter_coords, crosslink=None):
    import numpy as np
    result = {"heavy_bonds": [], "local_angles": [], "chirality": [], "guanidine_planes": [], "nonbonded_pairs": [], "expected_alkene_EZ": None}
    for b in top.bonds:
        if b.atom1.atomic_number > 1 and b.atom2.atomic_number > 1:
            result["heavy_bonds"].append([b.atom1.idx, b.atom2.idx, float(b.type.req)])
    for a in top.angles:
        atoms = [a.atom1, a.atom2, a.atom3]
        if all(x.atomic_number > 1 for x in atoms):
            result["local_angles"].append({"indices": [x.idx for x in atoms], "theteq": float(a.type.theteq)})
    for atom in spec["atoms"]:
        if atom["stereo"] in ("R", "S"):
            neighbors = sorted(a.idx for a in top.atoms[atom["index"]].bond_partners)
            require(len(neighbors) == 4, "Registered stereocenter must have four neighbors")
            p = parameter_coords[neighbors]
            sign = 1 if np.linalg.det(p[:3]-p[3]) > 0 else -1
            result["chirality"].append({"label": str(atom["residue"])+"_"+atom["name"], "indices": neighbors, "sign": sign})
    lookup = {(a["residue"], a["name"]): a["index"] for a in spec["atoms"]}
    result.update(staple_geometry(spec, crosslink))
    for r in spec["residues"]:
        if r["ccd"] == "HRG":
            result["guanidine_planes"].append([lookup[r["position"], n] for n in ("CZ", "NE", "NH1", "NH2")])
    heavy = [a for a in top.atoms if a.atomic_number > 1]
    radii = {6: 1.7, 7: 1.55, 8: 1.52, 9: 1.47, 15: 1.8, 16: 1.8, 17: 1.75, 35: 1.85, 53: 1.98}
    for i, a in enumerate(heavy):
        seen, front = {a.idx}, {a.idx}
        for _ in range(3):
            front = {b.idx for k in front for b in top.atoms[k].bond_partners} - seen
            seen |= front
        for b in heavy[i+1:]:
            if b.idx not in seen:
                result["nonbonded_pairs"].append([a.idx, b.idx, radii[a.atomic_number]+radii[b.atomic_number]])
    return result


def write_template(path, coords, spec):
    lines = ["REMARK 950 STAPLEFOLD SEQUENCE-BUILT REGISTERED CHEMISTRY; NO BOUND COORDINATES"]
    for i, atom in enumerate(spec["atoms"], 1):
        name = atom["name"]
        field = " " + name.ljust(3) if len(name) < 4 else name
        x, y, z = coords[atom["index"]]
        lines.append(f"ATOM  {i:5d} {field} {atom['pdb_resname']:3s} A{atom['residue']:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atom['element']:>2s}  ")
    path.write_text("\n".join(lines + ["TER", "END"]) + "\n", encoding="utf-8")


def generate(config, settings, output):
    import numpy as np
    import parmed as pmd
    import openmm as mm
    from openmm import app, unit
    from stapep.molecular_dynamics import Simulation
    from . import template as legacy
    out, params, spec = Path(output), Path(settings["graph_parameters_dir"]), config["chemistry"]
    out.mkdir(parents=True, exist_ok=False)
    audit = read_json(params / "parameter_audit.json")
    require(audit["status"] == "CHEMICAL_GRAPH_PARAMETER_AUDIT_PASS" and audit["graph_sha256"] == graph_hash(spec), "Parameter assets do not match the requested chemical graph")
    for name, digest in audit["files"].items():
        require(sha256(params / name) == digest, "Registered parameter file changed: " + name)
    top = pmd.load_file(str(params / "peptide.prmtop"), xyz=str(params / "peptide.inpcrd"))
    parameter_coords = np.asarray(top.coordinates)
    geom = geometry_spec(top, spec, parameter_coords, config["peptide"]["crosslink"])
    geom["peptide_omega"] = peptide_bond_definitions(spec)
    write_json(out / "geometry_spec.json", geom)
    write_json(out / "parameter_audit.json", audit)
    initial = sequence_positions(spec, params, out, settings)
    require(initial.shape == parameter_coords.shape and np.isfinite(initial).all(), "Invalid sequence-built coordinates")
    top.coordinates = initial
    system = top.createSystem(implicitSolvent=app.OBC2, soluteDielectric=1, solventDielectric=78.5, constraints=app.HBonds)
    seed = settings["random_seed"]
    integrator = mm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, settings.get("timestep_fs", 2.0)*unit.femtoseconds)
    integrator.setRandomNumberSeed(seed)
    integrator.setConstraintTolerance(1e-6)
    platform = mm.Platform.getPlatformByName(settings["platform"])
    # StaPep's Simulation is the physical execution module, with the audited
    # complete-graph Amber topology replacing the legacy split-residue builder.
    engine = Simulation(str(out))
    engine.system, engine.integrator, engine.platform = system, integrator, platform
    engine.nsteps = settings["steps"]
    engine.sim = app.Simulation(top.topology, system, integrator, platform, legacy.platform_properties(settings["platform"]))
    fixed = legacy.guided_positions(legacy, top, system, geom, list(range(len(top.atoms))), out, settings["platform"])
    initial_omega = peptide_omega_metrics(np.asarray(fixed.value_in_unit(unit.angstrom)), spec)
    write_json(out / "initialized_peptide_omega.json", initial_omega)
    require(initial_omega["unexpected_cis_peptide_events"] == 0, "Secondary peptide amide initialization remains cis")
    engine.sim.context.setPositions(fixed)
    engine.minimize()
    minimized = engine.sim.context.getState(getPositions=True, getEnergy=True)
    mincoords = np.asarray(minimized.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    metrics = legacy.geometry(mincoords[None], geom)
    write_json(out / "minimized_geometry.json", metrics)
    require(not legacy.issues(metrics, True), "Sequence-built minimization geometry held: " + repr(legacy.issues(metrics, True)))
    (out / "system.xml").write_text(mm.XmlSerializer.serialize(system))
    recorder = legacy.ArrayReporter(out, len(top.atoms), settings["steps"], settings["report_interval"])
    engine.sim.reporters.append(recorder)
    engine.sim.context.setVelocitiesToTemperature(300*unit.kelvin, seed+1)
    try:
        engine.run()
    finally:
        recorder.close()
    frames = settings["steps"] // settings["report_interval"]
    require(recorder.count == frames, "Incomplete MD trajectory")
    trajectory = np.load(out / "trajectory_A.npy", mmap_mode="r")
    temporal = legacy.temporal_qc(trajectory, geom, out, frames//5, settings.get("temporal_bond_policy", "strict"))
    omega = peptide_omega_metrics(trajectory, spec)
    write_json(out / "peptide_omega_qc.json", omega)
    require(not omega["unexpected_cis_hold_reasons"], "Deep, sustained or frequent cis secondary peptide amide geometry")
    require(not temporal["hold_reasons"], "MD chemistry/geometry held: " + repr(temporal["hold_reasons"]))
    ca = [a["index"] for a in spec["atoms"] if a["name"] == "CA"]
    frame = legacy.nearest_frame(trajectory, ca, frames//5)
    engine.sim.context.setPositions(np.asarray(trajectory[frame])*unit.angstrom)
    engine.minimize()
    coords = np.asarray(engine.sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    metrics = legacy.geometry(coords[None], geom)
    require(not legacy.issues(metrics, True), "Representative template geometry held: " + repr(legacy.issues(metrics, True)))
    final_omega = peptide_omega_metrics(coords, spec)
    write_json(out / "final_peptide_omega.json", final_omega)
    validate_final_peptide_omega(final_omega)
    path = out / "template.pdb"
    write_template(path, coords, spec)
    write_json(out / "template_provenance.json", {"status": "REGISTERED_GRAPH_STAPEP_TEMPLATE_PASS", "backend": "molecular_graph", "forcefield": audit["forcefield"], "parameterization_scope": "entire capped peptide; not the legacy ff14SB split-residue model", "net_charge": spec["net_charge"], "protonation_policy": spec["protonation_policy"], "initialization": settings["initialization"], "bound_structure_coordinates_used": False, "MD_steps": settings["steps"], "timestep_fs": settings.get("timestep_fs", 2.0), "frames": frames, "representative_frame": frame, "temporal_qc": temporal, "peptide_omega": omega, "geometry": metrics, "parameter_audit": audit, "pdb_sha256": sha256(path)})
    return path
