"""Versioned, auditable StaPep notebook template workflow.

The original PrepareProt and Simulation are the scientific implementation.
This adapter fixes only explicit topology/identity defects and records them;
it adds no restraints, alternative integrator, or post-MD minimization.
"""
from __future__ import annotations

import gc
import shutil
import inspect
from pathlib import Path
import re
import subprocess
import time

from staplefold.chemistry import graph_hash
from staplefold.template_protocol import load_strict_manifest, PROTOCOL_ID, verify_upstream_source, amber_parameter_files
from staplefold.io import require, read_json, write_json, sha256
from staplefold import chemistry, residue_contract, stereo_contract, stereo_geometry


def _file_manifest(paths):
    return {str(Path(p).resolve()): sha256(Path(p)) for p in paths}


def _native_pdb(topology, positions, path):
    from openmm import app
    with Path(path).open("w") as handle:
        app.PDBFile.writeFile(topology, positions, handle, keepIds=True)


def _independent_audit(config, manifest, params, build, coordinates, output, label, geometry, enforce=True):
    from .strict_validation import audit
    import os
    validator = Path(__file__).with_name("strict_validation.py")
    report = audit(config, build/"pep_vac.prmtop", coordinates, manifest,
                   os.environ["AMBERHOME"], check_geometry=geometry)
    report["validator_sha256"] = sha256(validator)
    write_json(output/("independent_"+label+".json"), report)
    if enforce:
        require(report["status"] == "PASS", f"Independent {label} rejected: {report['errors']}")
    return report


def expected_esmfold_sequence(manifest):
    """The notebook maps every nonstandard residue to A, never parent letters."""
    tokens = manifest["sequence"].split("-")
    nonstandard = {"B", "Aib", "X", "S3", "S5", "S8", "R3", "R5", "R8"} | set(manifest["additional_residues"])
    expected = "".join("A" if token in nonstandard else token for token in tokens
                       if token not in {"ACE", "NME", "Ac", "NH2"})
    require(expected and set(expected) <= set("ACDEFGHIKLMNPQRSTVWY"), "Invalid strict ESMFold sequence")
    return expected


def terminal_amide_position(spec):
    """Identify NH2 from the complete terminal graph, not a blanket default."""
    last = spec["residues"][-1]["position"]
    atoms = [a for a in spec["atoms"] if a["residue"] == last]
    if len(atoms) != 1 or atoms[0]["element"] != "N" or atoms[0]["formal_charge"] != 0:
        return None
    atom = atoms[0]
    bonds = [b for b in spec["bonds"] if atom["index"] in b["atoms"]]
    if len(bonds) != 1 or bonds[0]["order"] != 1:
        return None
    partner = next(i for i in bonds[0]["atoms"] if i != atom["index"])
    carbon = spec["atoms"][partner]
    if carbon["element"] != "C" or carbon["residue"] != last-1:
        return None
    carbonyl = any(b["order"] == 2 and partner in b["atoms"] and
                   any(spec["atoms"][i]["element"] == "O" for i in b["atoms"] if i != partner)
                   for b in spec["bonds"])
    return last if carbonyl else None


def _verify_upstream_sources(manifest, package_root):
    """A changed implementation must receive a new reviewed protocol version."""
    return [Path(p) for p in verify_upstream_source(package_root, manifest)]


def _verify_backbone(top, spec, manifest, graph_to_top, output):
    import numpy as np
    raw = {}
    for line in (output/"esmfold_raw.pdb").read_text().splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() in {"N", "CA", "C", "O"}:
            raw[(int(line[22:26]), line[12:16].strip())] = np.array([float(line[a:b]) for a,b in ((30,38),(38,46),(46,54))])
    backbone = [];positions = [i for i,t in enumerate(manifest["sequence"].split("-"),1)
                               if t not in {"Ac","ACE","NH2","NME"}]
    lookup = {(a["residue"],a["name"]):a["index"] for a in spec["atoms"]}
    for raw_pos, position in enumerate(positions,1):
        for name in ("N","CA","C","O"):
            require((raw_pos,name) in raw and (position,name) in lookup, "ESMFold backbone atom identity is incomplete")
            actual = top.coordinates[graph_to_top[lookup[(position,name)]]]
            backbone.append(float(np.linalg.norm(actual-raw[(raw_pos,name)])))
    require(backbone and max(backbone)<=.002, "LEaP construction changed ESMFold backbone coordinates")
    write_json(output/"ESMFOLD_BACKBONE_TRANSFER.json", dict(status="PASS",atoms=len(backbone),
               max_difference_angstrom=max(backbone),bound_structure_coordinates_used=False))


def _setup_simulation(build, output):
    from stapep.molecular_dynamics import Simulation
    from openmm import XmlSerializer
    sim = Simulation(str(build))
    sim.setup(type="implicit", solvent="water", temperature=300, friction=1,
              timestep=2, interval=100, nsteps=500000)
    require(type(sim.integrator).__name__ == "LangevinIntegrator", "Upstream integrator changed")
    require(sim.platform.getName() == "CUDA", "Upstream CUDA selection changed")
    require(sim.integrator.getRandomNumberSeed() == 0, "Upstream random seed changed")
    require(sim.system.getNumConstraints() == 0, "Unexpected MD constraints")
    forces = [type(sim.system.getForce(i)).__name__ for i in range(sim.system.getNumForces())]
    require("CustomExternalForce" not in forces and "CustomBondForce" not in forces,
            "Unexpected added restraint force")
    (output/"system.xml").write_text(XmlSerializer.serialize(sim.system))
    (output/"integrator.xml").write_text(XmlSerializer.serialize(sim.integrator))
    return sim, forces


def _minimize(sim, config, manifest, params, build, output, graph_to_top):
    import numpy as np
    from openmm import unit, XmlSerializer
    sim.minimize()
    state = sim.sim.context.getState(getPositions=True, getEnergy=True)
    xyz = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    energy = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    require(np.isfinite(xyz).all() and np.isfinite(energy), "Nonfinite minimization output")
    _canonical_pdb(output/"minimized.pdb", xyz, config["chemistry"], graph_to_top)
    _native_pdb(sim.pep_solv.topology, state.getPositions(), output/"minimized_native.pdb")
    np.save(output/"minimized_coordinates.npy", xyz)
    (output/"minimized_state.xml").write_text(XmlSerializer.serialize(state))
    report = _independent_audit(config, manifest, params, build, output/"minimized_coordinates.npy",
                               output, "minimized_geometry", geometry=True, enforce=False)
    return energy, report


def select_representative(pcp, pytraj, path):
    """Return the real frame chosen by the original helper, after its alignment.

    pytraj.rmsd mutates coordinates by default. Calling it again would change
    both the frame alignment and potentially the selected index.
    """
    import numpy as np
    original_rmsd = pytraj.rmsd
    captured = []
    def capture_rmsd(*args, **kwargs):
        result = original_rmsd(*args, **kwargs)
        captured.append(np.asarray(result).copy())
        return result
    pytraj.rmsd = capture_rmsd
    try:
        pcp._save_mean_structure(str(path))
    finally:
        pytraj.rmsd = original_rmsd
    require(len(captured) == 1, "Upstream helper RMSD call count changed")
    rmsd = captured[0]
    require(rmsd.ndim == 1 and len(rmsd) == pcp.trajectory.n_frames and np.isfinite(rmsd).all(),
            "Upstream helper RMSD output changed")
    chosen = int(np.argmin(rmsd))
    selected = np.asarray(pcp.trajectory[chosen].to_ndarray()).copy()
    return chosen, selected, rmsd


def _canonical_pdb(path, xyz, spec, graph_to_top):
    """Restore identifiers only; never alter the selected Cartesian positions."""
    import numpy as np
    xyz = np.asarray(xyz)
    require(np.isfinite(xyz).all(), "Nonfinite coordinates cannot be exported")
    rows = ["REMARK 950 STAPLEFOLD STRICT STAPEP; IDENTIFIERS RESTORED ONLY"]
    for serial, atom in enumerate(spec["atoms"], 1):
        name = atom["name"]
        require(0 < len(name) <= 4, "PDB atom name exceeds supported width")
        field = " " + name.ljust(3) if len(name) < 4 else name
        x, y, z = xyz[graph_to_top[atom["index"]]]
        rows.append(
            f"ATOM  {serial:5d} {field} {atom['pdb_resname']:3s} A{atom['residue']:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atom['element']:>2s}  "
        )
    Path(path).write_text("\n".join(rows + ["TER", "END"]) + "\n")


def _topology_identity(top, spec, manifest, output):
    from collections import Counter
    from rdkit import Chem
    expected = {(int(a["residue"]), a["name"]): a for a in spec["atoms"]}
    require(len(expected) == len(spec["atoms"]), "Duplicate registered atom identity")
    require(len(top.residues) == len(spec["residues"]), "Constructed residue count changed")
    renames = manifest.get("atom_name_map", {})
    observed, graph_to_top, top_to_graph = {}, {}, {}
    for atom in top.atoms:
        if atom.atomic_number <= 1:
            continue
        residue = atom.residue.idx + 1
        name = renames.get(f"{residue}:{atom.name}", atom.name)
        key = (residue, name)
        require(key not in observed, f"Duplicate mapped atom {key}")
        observed[key] = atom
    missing, extra = sorted(set(expected)-set(observed)), sorted(set(observed)-set(expected))
    require(not missing and not extra, f"Heavy atom identity mismatch: missing={missing}; extra={extra}")
    pt = Chem.GetPeriodicTable()
    for key, record in expected.items():
        atom = observed[key]
        require(atom.atomic_number == pt.GetAtomicNumber(record["element"]), f"Element changed at {key}")
        graph_to_top[int(record["index"])] = int(atom.idx)
        top_to_graph[int(atom.idx)] = int(record["index"])
    expected_bonds = {tuple(sorted(int(i) for i in b["atoms"])) for b in spec["bonds"]}
    observed_bonds = set()
    for bond in top.bonds:
        if bond.atom1.atomic_number > 1 and bond.atom2.atomic_number > 1:
            require(bond.type is not None and float(bond.type.k) > 0, "Unparameterized heavy bond")
            observed_bonds.add(tuple(sorted((top_to_graph[bond.atom1.idx], top_to_graph[bond.atom2.idx]))))
    require(expected_bonds == observed_bonds,
            f"Heavy bond mismatch: missing={sorted(expected_bonds-observed_bonds)}, extra={sorted(observed_bonds-expected_bonds)}")
    for category in ("angles", "dihedrals"):
        require(all(x.type is not None for x in getattr(top, category)), f"Missing {category} parameters")
    charge = float(sum(a.charge for a in top.atoms))
    expected_charge = float(manifest["expected_net_charge"])
    require(abs(charge-expected_charge) < 0.002, f"Net charge {charge} differs from expected {expected_charge}")
    report = {
        "status": "HEAVY_ATOM_AND_BOND_IDENTITY_PASS",
        "registered_graph_sha256": graph_hash(spec),
        "residues": len(top.residues), "heavy_atoms": len(expected), "all_atoms": len(top.atoms),
        "heavy_bonds": len(expected_bonds), "total_partial_charge": charge,
        "expected_net_charge": expected_charge,
        "native_residue_names": [r.name for r in top.residues],
        "graph_atom_index_to_topology_index": {str(k): v for k, v in graph_to_top.items()},
        "atom_name_map": renames,
        "limits": "Prmtop connectivity does not encode chemical bond order or prove stereochemistry; independent audit required.",
    }
    write_json(Path(output)/"topology_identity.json", report)
    return graph_to_top


def _prepare_class(base, manifest, spec, output):
    """Preserve upstream generation, then apply logged chemistry correctness fixes."""
    class StrictPrepareProt(base):
        def _gen_tleap_file(self, *args, **kwargs):
            path = Path(super()._gen_tleap_file(*args, **kwargs))
            original = path.read_text()
            (Path(self.output)/"tleap_upstream_generated.in").write_text(original)
            model = Path(self.output)/"model.pdb"
            before = model.read_text()
            (Path(self.output)/"model_upstream_generated.pdb").write_text(before)
            residue_keys = []
            for line in before.splitlines():
                if line.startswith(("ATOM  ", "HETATM")):
                    key = line[21:27]
                    if key not in residue_keys:
                        residue_keys.append(key)
            require(len(residue_keys) == len(spec["residues"]), "Upstream PDB residue count disagrees with registered capped peptide")
            native_names = manifest.get("amber_residue_names")
            require(native_names and len(native_names) == len(residue_keys), "Exact Amber residue names are required")
            amide = terminal_amide_position(spec)
            require((native_names[-1] == "NHE") == (amide is not None),
                    "NHE terminal amide must match the registered chemical graph; no automatic capping")
            corrections, new_lines = [], []
            for line in before.splitlines():
                if line.startswith(("ATOM  ", "HETATM")):
                    pos = residue_keys.index(line[21:27])
                    target = str(native_names[pos])
                    require(1 <= len(target) <= 3, "Amber residue alias must fit PDB")
                    if line[17:20].strip() != target:
                        fix = {"residue": pos+1, "from": line[17:20].strip(), "to": target}
                        if fix not in corrections:
                            corrections.append(fix)
                        line = line[:17] + f"{target:>3s}" + line[20:]
                    # LEaP dot selectors use the PDB residue number. Upstream
                    # creates ACE 0 and a noncontiguous terminal cap number;
                    # the registered full-capped graph uses positions 1..N.
                    line = line[:22] + f"{pos+1:4d}" + " " + line[27:]
                new_lines.append(line)
            model.write_text("\n".join(new_lines)+"\n")
            rows = manifest.get("covalent_info", [])
            require(not self._stapled_idx, "Use explicit residue aliases to avoid upstream implicit staple pairing")
            lines = [line for line in original.splitlines() if not line.lstrip().startswith("bond ")]
            insert = next(i for i, line in enumerate(lines) if line.startswith("pep ="))
            extra_loads = []
            for row in rows:
                command = "loadAmberParams " + str(Path(row["Frcmod"]).resolve())
                if command not in lines and command not in extra_loads:
                    extra_loads.append(command)
            require(not manifest.get("cap_leap_lines"), "Unreviewed LEaP commands are not accepted")
            lines[insert:insert] = extra_loads
            insert = next(i for i, line in enumerate(lines) if line.startswith("saveAmberParm"))
            order_names = {1: "S", 2: "D", 3: "T"}
            bonds = [f"bond pep.{int(r['Res1'])}.{r['Atom1']} pep.{int(r['Res2'])}.{r['Atom2']} \"{order_names[int(r['nBonds'])]}\"" for r in rows]
            lines[insert:insert] = bonds
            path.write_text("\n".join(lines)+"\n")
            write_json(Path(output)/"upstream_adapter_fixes.json", {
                "upstream_source_unchanged": True,
                "residue_name_corrections": corrections,
                "residue_number_correction": "Normalize full capped PDB residues to registered 1..N for LEaP numeric selectors; coordinates unchanged.",
                "terminal_amide_reason": "PrepareProt accepts NH2 but inserts NME; native Amber NHE preserves NH2 chemistry.",
                "covalent_rows": rows,
                "covalent_fix_reason": "Upstream repeats row 0 and omits nBonds; use every supplied numeric row and bond order.",
                "additional_parameter_loads": extra_loads,
                "geometric_repairs_added": False,
            })
            return str(path)

        def _gen_prmtop_and_inpcrd_file(self, **kwargs):
            path = self._gen_tleap_file(additional_residues=self.additional_residues,
                                        covalent_info=self.covalent_info, **kwargs)
            result = subprocess.run(["tleap", "-f", Path(path).name], cwd=self.output,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            (Path(self.output)/"tleap.stdout.log").write_text(result.stdout)
            result.check_returncode()
            errors = re.findall(r"Errors\s*=\s*(\d+)", result.stdout)
            require(errors and all(int(n) == 0 for n in errors), "LEaP did not explicitly report Errors = 0")
            for name in ("pep_vac.prmtop", "pep_vac.inpcrd", "pep.prmtop", "pep.inpcrd"):
                require((Path(self.output)/name).is_file(), f"LEaP output missing: {name}")
    return StrictPrepareProt


def _install_local_esm(esm, expected, settings, output):
    import torch
    from transformers import EsmForProteinFolding
    original = esm.predict_pdb
    state = {"calls": 0, "model": None}
    model_path = Path(settings["esmfold_model"]).resolve()
    require(model_path.is_dir(), "Local ESMFold model does not exist")
    require(settings.get("esm_device", "cpu") == "cpu", "Strict upstream predict_pdb default device is CPU")

    def predict(sequence, device="cpu"):
        require(sequence == expected, f"Upstream ESMFold sequence differs: {sequence} != {expected}")
        require(device == "cpu", "Strict upstream CPU ESMFold device changed")
        require(state["calls"] == 0, "Expected exactly one ESMFold initialization")
        state["calls"] += 1
        (Path(output)/"esmfold_input.txt").write_text(sequence+"\n")
        model = EsmForProteinFolding.from_pretrained(str(model_path), low_cpu_mem_usage=True, local_files_only=True)
        state["model"] = model
        model.esm = model.esm.float()
        model = model.to(torch.device(device))
        model.trunk.set_chunk_size(64)
        with torch.no_grad():
            pdb = model.infer_pdb(sequence)
        (Path(output)/"esmfold_raw.pdb").write_text(pdb)
        files = [p for p in model_path.iterdir() if p.is_file()]
        write_json(Path(output)/"esmfold_model.json", {
            "path": str(model_path), "local_files_only": True, "device": device,
            "trunk_chunk_size": 64, "esm_dtype": str(next(model.esm.parameters()).dtype),
            "model_training": bool(model.training), "calls": state["calls"],
            "source_sha256": sha256(inspect.getfile(esm)),
            "model_files": {p.name: {"bytes": p.stat().st_size} for p in files},
            "small_file_sha256": {p.name: sha256(p) for p in files if p.stat().st_size < 1000000},
            "tokenizer_note": "infer_pdb tokenizes internally; unused upstream AutoTokenizer call omitted only for local loading.",
        })
        return pdb

    esm.predict_pdb = predict
    return original, state


def generate(config, settings, output):
    import numpy as np
    import pandas as pd
    import parmed as pmd
    import pytraj as pt
    from openmm import unit
    import stapep.esmfold as esm
    from stapep.molecular_dynamics import PrepareProt, Simulation
    from stapep.utils import SeqPreProcessing, PhysicochemicalPredictor

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    build = output/"build"
    build.mkdir(exist_ok=False)
    spec = config["chemistry"]
    params = Path(settings["graph_parameters_dir"]).resolve()
    manifest = load_strict_manifest(config, params)
    write_json(output/"strict_manifest.json", manifest)
    require(settings.get("protocol") == PROTOCOL_ID, "Wrong strict template protocol")
    upstream_sources = _verify_upstream_sources(manifest, Path(inspect.getfile(PrepareProt)).parent)
    amber_sources = amber_parameter_files(settings["amberhome"])
    require(Path(inspect.getfile(PhysicochemicalPredictor)).resolve() == Path(inspect.getfile(PrepareProt)).parent/"utils.py", "StaPep modules come from different installations")
    require(Path(inspect.getfile(esm)).resolve() == Path(inspect.getfile(PrepareProt)).parent/"esmfold.py", "ESMFold adapter source comes from a different installation")
    require(settings["initialization"] == "esmfold", "Strict workflow requires ESMFold")
    require(int(settings["steps"]) == 500000, "Strict protocol requires 500000 MD steps")
    require(float(settings.get("timestep_fs", 2.0)) == 2.0, "Strict protocol requires 2 fs timestep")
    require(int(settings["report_interval"]) == 100, "Strict protocol requires interval 100")
    require(settings.get("random_seed", 0) in (None, 0), "Strict upstream default integrator random seed is 0; remove inherited random_seed")
    require(settings["platform"] == "CUDA", "Strict protocol uses CUDA mixed as upstream")
    sequence = manifest["sequence"]
    additional = manifest["additional_residues"]
    seqpp = SeqPreProcessing(additional)
    tokens = seqpp._seq_to_list(sequence)
    require(tokens == sequence.split("-"), "Upstream token parsing differs from the audited sequence")
    expected = expected_esmfold_sequence(manifest)
    write_json(output/"initialization.json", {
        "method": "ESMFold through original PrepareProt._seq_to_pdb",
        "stapep_sequence": sequence, "esmfold_sequence": expected,
        "nonstandard_replacement": "A", "terminal_caps_removed_from_esmfold_input": True,
        "bound_structure_coordinates_used": False,
        "structure_construction": "PrepareProt PDB editing and LEaP sidechain completion",
    })
    original, model_state = _install_local_esm(esm, expected, settings, output)
    start = time.time()
    try:
        cls = _prepare_class(PrepareProt, manifest, spec, output)
        covalent = pd.DataFrame(manifest["covalent_info"]) if manifest.get("covalent_info") else None
        prep = cls(sequence, str(build), method="alphafold", additional_residues=additional, covalent_info=covalent)
        prep._gen_prmtop_and_inpcrd_file(local=True)
        require(model_state["calls"] == 1, "No verified ESMFold initialization occurred")
    finally:
        esm.predict_pdb = original
        model_state["model"] = None
        gc.collect()
        import torch
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    top = pmd.load_file(str(build/"pep_vac.prmtop"), str(build/"pep_vac.inpcrd"))
    graph_to_top = _topology_identity(top, spec, manifest, output)
    _verify_backbone(top, spec, manifest, graph_to_top, output)
    _canonical_pdb(output/"initial_structure.pdb", top.coordinates, spec, graph_to_top)
    np.save(output/"initial_coordinates.npy", top.coordinates)
    _independent_audit(config, manifest, params, build, build/"pep_vac.inpcrd",
                       output, "initial_topology", geometry=False)
    _independent_audit(config, manifest, params, build, output/"initial_coordinates.npy",
                       output, "initial_geometry", geometry=True, enforce=False)
    sim, force_names = _setup_simulation(build, output)
    minimum_energy, minimum_report = _minimize(sim, config, manifest, params, build, output, graph_to_top)
    zbuild_report = {"status": "NOT_REQUIRED", "rebuild_attempts": 0}
    if minimum_report["status"] != "PASS":
        from .strict_stereo import should_rebuild, rebuild
        require(should_rebuild(spec, minimum_report), f"Independent minimized geometry rejected: {minimum_report['errors']}")
        for name in ("minimized.pdb", "minimized_native.pdb", "minimized_coordinates.npy", "minimized_state.xml", "independent_minimized_geometry.json"):
            shutil.copy2(output/name, output/("rejected_"+name))
        _canonical_pdb(output/"leap_original_structure.pdb", top.coordinates, spec, graph_to_top)
        del sim
        gc.collect()
        top, zbuild_report = rebuild(config, manifest, build, output, top, minimum_report)
        _independent_audit(config, manifest, params, build, output/"rejected_minimized_coordinates.npy",
                           output, "rejected_minimized_geometry", geometry=True, enforce=False)
        _independent_audit(config, manifest, params, build, output/"leap_original.inpcrd",
                           output, "leap_original_topology", geometry=False)
        _independent_audit(config, manifest, params, build, output/"leap_original_coordinates.npy",
                           output, "leap_original_geometry", geometry=True, enforce=False)
        _verify_backbone(top, spec, manifest, graph_to_top, output)
        _canonical_pdb(output/"initial_structure.pdb", top.coordinates, spec, graph_to_top)
        np.save(output/"initial_coordinates.npy", top.coordinates)
        _independent_audit(config, manifest, params, build, build/"pep_vac.inpcrd", output, "initial_topology", geometry=False)
        _independent_audit(config, manifest, params, build, output/"initial_coordinates.npy",
                           output, "initial_geometry", geometry=True, enforce=False)
        sim, force_names = _setup_simulation(build, output)
        minimum_energy, minimum_report = _minimize(sim, config, manifest, params, build, output, graph_to_top)
    require(minimum_report["status"] == "PASS", f"Independent minimized geometry rejected after one rebuild: {minimum_report['errors']}")
    md_start = time.time()
    sim.run()
    md_seconds = time.time()-md_start
    require(sim.sim.currentStep == 500000, "MD stopped before 500000 steps")
    state = sim.sim.context.getState(getPositions=True, getEnergy=True)
    last = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    last_energy = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    require(np.isfinite(last).all() and np.isfinite(last_energy), "Nonfinite MD final state")
    _canonical_pdb(output/"last_frame.pdb", last, spec, graph_to_top)
    _native_pdb(sim.pep_solv.topology, state.getPositions(), output/"last_frame_native.pdb")
    np.save(output/"last_coordinates.npy", last)
    (output/"last_state.xml").write_text(__import__("openmm").XmlSerializer.serialize(state))
    properties = {}
    for name in sim.platform.getPropertyNames():
        try:
            properties[name] = sim.platform.getPropertyValue(sim.sim.context, name)
        except Exception:
            pass
    md_report = {
        "implementation": "upstream Simulation.setup -> minimize -> run",
        "nsteps_requested": 500000, "current_step": int(sim.sim.currentStep),
        "timestep_fs": float(sim.integrator.getStepSize().value_in_unit(unit.femtosecond)),
        "simulated_time_ns": 1.0, "report_interval_steps": 100,
        "integrator": type(sim.integrator).__name__, "random_number_seed": sim.integrator.getRandomNumberSeed(),
        "explicit_velocity_initialization": False, "temperature_K": 300, "friction_per_ps": 1,
        "solvent_model": "OBC2", "solute_dielectric": 1.0, "solvent_dielectric": 78.5,
        "platform": sim.platform.getName(), "platform_properties": properties,
        "constraints": sim.system.getNumConstraints(), "forces": force_names,
        "minimized_potential_energy_kJ_mol": minimum_energy,
        "last_potential_energy_kJ_mol": last_energy, "MD_wall_seconds": md_seconds,
        "extra_restraints": False, "post_MD_minimization": False,
    }
    write_json(output/"MD_EXECUTION.json", md_report)
    _independent_audit(config, manifest, params, build, output/"last_coordinates.npy",
                       output, "last_geometry", geometry=True)
    # The actual upstream helper aligns all frames, then selects a real frame
    # nearest the mean by C-alpha RMSD. It does not export an average geometry.
    pcp = PhysicochemicalPredictor(sequence=sequence, topology_file=str(build/"pep_vac.prmtop"),
                                  trajectory_file=str(build/"traj.dcd"), start_frame=0)
    trajectory = pcp.trajectory
    require(trajectory.n_frames == 5000, f"Expected 5000 trajectory frames, received {trajectory.n_frames}")
    require(np.isfinite(trajectory.xyz).all(), "Trajectory contains nonfinite coordinates")
    representative = output/"upstream_mean_representative.pdb"
    chosen, selected, rmsd = select_representative(pcp, pt, representative)
    np.save(output/"selected_coordinates.npy", selected)
    _independent_audit(config, manifest, params, build, output/"selected_coordinates.npy",
                       output, "selected_geometry", geometry=True)
    helper_coordinates = pmd.load_file(str(representative)).coordinates
    require(helper_coordinates.shape == selected.shape, "Helper export atom count changed")
    require(np.max(np.abs(helper_coordinates-selected)) <= 0.0006, "Helper export differs from selected real frame")
    _canonical_pdb(output/"template.pdb", selected, spec, graph_to_top)
    selection = {
        "implementation": "PhysicochemicalPredictor._save_mean_structure",
        "selection": "real trajectory frame nearest aligned trajectory mean by C-alpha RMSD",
        "alignment": "get_trajectory all-atom superpose against initial mean, then helper rmsd(mask=@CA, update_coordinate=True) aligns each frame to its mean before exporting argmin",
        "start_frame": 0, "frames": int(trajectory.n_frames),
        "selected_frame_index_zero_based": chosen, "selected_MD_step": (chosen+1)*100,
        "selected_time_ps": (chosen+1)*0.2,
        "selected_CA_RMSD_to_mean_angstrom": float(rmsd[chosen]),
        "Cartesian_mean_exported": False, "post_selection_minimization": False,
        "template_coordinate_operation": "identity/name restoration only; PDB 0.001 A rounding",
        "helper_export_max_absolute_coordinate_difference_angstrom": float(np.max(np.abs(helper_coordinates-selected))),
    }
    write_json(output/"OUTPUT_SELECTION.json", selection)
    source_files = upstream_sources + [Path(__file__), Path(__file__).with_name("strict_validation.py"), Path(__file__).with_name("strict_stereo.py")]
    source_files.append(Path(inspect.getfile(load_strict_manifest)))
    source_files.extend(Path(module.__file__) for module in
                        (chemistry, residue_contract, stereo_contract, stereo_geometry))
    parameter_files = [params/"strict_manifest.json"]
    parameter_files.extend(Path(p) for pair in additional.values() for p in pair)
    parameter_files.extend(Path(row["Frcmod"]) for row in manifest.get("covalent_info", []))
    provenance = {
        "status": "STRICT_STAPEP_TEMPLATE_GENERATED",
        "protocol": PROTOCOL_ID,
        "explicit_stereochemistry_construction": zbuild_report,
        "backend": "stapep PrepareProt + Simulation", "chemical_graph_sha256": graph_hash(spec),
        "stereo_reference_sha256": stereo_contract.stereo_reference_sha256(spec),
        "force_field": "ff14SB standard residues plus explicit nonstandard residue/link assets",
        "parameter_manifest_sha256": sha256(params/"strict_manifest.json"),
        "parameter_files": _file_manifest(sorted(set(parameter_files))),
        "amber_ff14sb_files": amber_sources,
        "source_files": _file_manifest(source_files),
        "sequence": sequence, "ESMFold_input": expected,
        "initialization": "esmfold", "bound_structure_coordinates_used": False,
        "MD_steps": 500000, "timestep_fs": 2.0, "MD_ns": 1.0,
        "trajectory_frames": int(trajectory.n_frames), "selected_frame_index_zero_based": chosen,
        "selection": selection["selection"], "post_MD_minimization": False,
        "extra_restraints": False, "AF3_prediction_run": False,
        "total_wall_seconds": time.time()-start,
        "independent_topology_stereochemistry_geometry_audit_passed": True,
        "terminal_amide": {"graph_position": terminal_amide_position(spec),
                            "restored_according_to_registered_graph": True,
                            "full_hydrogen_representative": "upstream_mean_representative.pdb",
                            "template_pdb_contains_heavy_atoms_only": True},
        "output_files": _file_manifest([output/n for n in (
            "template.pdb", "esmfold_raw.pdb", "initial_structure.pdb", "minimized.pdb", "last_frame.pdb",
            "upstream_mean_representative.pdb", "MD_EXECUTION.json", "OUTPUT_SELECTION.json", "topology_identity.json")]),
    }
    write_json(output/"template_provenance.json", provenance)
    return output/"template.pdb"
