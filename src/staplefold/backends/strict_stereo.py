"""One controlled stereochemistry rebuild; no simulation restraints.

The ordinary upstream minimization remains the first attempt. Only a pure
E/Z failure permits a single reconstruction from the untouched LEaP input.
"""
from pathlib import Path
import shutil

from staplefold.io import require, sha256, write_json


def should_rebuild(spec, report):
    staple = spec.get("staple", {})
    return (report.get("status") == "FAIL" and
            set(report.get("errors", [])) == {"STAPLE_EZ_DIFFERS"} and
            staple.get("order") == 2 and staple.get("stereo") in {"E", "Z"})


def construct_ps5(top, row, stereo, starts=20):
    """Construct the declared PS5-PS5 alkene using sidechain rotors only.

    This is the validated pilot geometry construction generalized from Z to
    either explicitly declared E or Z. Standard backbone and alpha methyl
    coordinates are protected. Unsupported link chemistries are rejected.
    """
    import numpy as np
    from scipy.optimize import least_squares
    require(stereo in {"E", "Z"}, "Explicit E or Z stereo is required")
    require(row.get("nBonds") == 2, "Stereo construction requires a double bond")
    xyz = np.asarray(top.coordinates).copy()
    require(np.isfinite(xyz).all(), "Invalid construction input coordinates")
    ends, neighbors, hydrogens, rotors = [], [], [], []
    protected = set()
    for side in (1, 2):
        residue = top.residues[int(row[f"Res{side}"])-1]
        require(residue.name == "PS5", "E/Z rebuild currently supports audited PS5-PS5 chemistry only; provide separately audited construction for this chemistry")
        byname = {a.name: a for a in residue.atoms}
        require({"N", "CA", "C", "O", "C7", "C5", "C4", "C3", "C2"} <= set(byname), "PS5 atom identities differ from the audited construction")
        end = byname[row[f"Atom{side}"]]
        require(end.name == "C2", "PS5 double bond must join C2 atoms")
        heavy = [a for a in end.bond_partners if a.residue is residue and a.atomic_number > 1]
        hydrogen = [a for a in end.bond_partners if a.atomic_number == 1]
        require(len(heavy) == len(hydrogen) == 1, "Alkene endpoint hydrogen/neighbor identity differs")
        ends.append(end.idx);neighbors.append(heavy[0].idx);hydrogens.append(hydrogen[0].idx)
        protected.update(a.idx for a in residue.atoms if a.name == "C7" or any(b.name == "C7" for b in a.bond_partners))
        for near, far in (("CA", "C5"), ("C5", "C4"), ("C4", "C3"), ("C3", "C2")):
            proximal, distal = byname[near], byname[far]
            require(distal in proximal.bond_partners, "PS5 rotor connectivity differs")
            seen, stack, group = {proximal.idx}, [distal], []
            while stack:
                atom = stack.pop()
                if atom.idx in seen or atom.residue is not residue:
                    continue
                seen.add(atom.idx);group.append(atom.idx);stack.extend(atom.bond_partners)
            require(not ({byname[n].idx for n in ("N", "CA", "C", "O", "C7")} & set(group)), "Stereo rotor would move protected atoms")
            rotors.append((proximal.idx, distal.idx, np.asarray(group, dtype=int)))
    protected.update(a.idx for a in top.atoms if a.name in {"N", "CA", "C", "O"})
    protected = sorted(protected)
    left, a, b, right, ha, hb = neighbors[0], ends[0], ends[1], neighbors[1], hydrogens[0], hydrogens[1]

    def unit(v):
        return v/max(float(np.linalg.norm(v)), 1e-12)

    def measure(x):
        axis = unit(x[b]-x[a]);la, rb = unit(x[left]-x[a]), unit(x[right]-x[b])
        pa, pb = unit(la-la.dot(axis)*axis), unit(rb-rb.dot(axis)*axis)
        deviation = float(np.degrees(np.arccos(np.clip(pa.dot(pb), -1, 1))))
        return dict(bond_angstrom=float(np.linalg.norm(x[a]-x[b])),
                    cis_deviation_deg=deviation, actual_EZ="E" if deviation>90 else "Z")

    def rotated(theta):
        x = xyz.copy()
        for t, (proximal, distal, group) in zip(theta, rotors):
            origin = x[proximal].copy();axis = unit(x[distal]-origin);v = x[group]-origin
            x[group] = origin+v*np.cos(t)+np.cross(axis,v)*np.sin(t)+np.outer(v@axis,axis)*(1-np.cos(t))
        return x

    sign = 1 if stereo == "Z" else -1
    def residual(theta):
        x=rotated(theta);axis=unit(x[b]-x[a]);la,rb=unit(x[left]-x[a]),unit(x[right]-x[b])
        pa,pb=unit(la-la.dot(axis)*axis),unit(rb-rb.dot(axis)*axis)
        return np.r_[5*(np.linalg.norm(x[a]-x[b])-1.34), 2*(la.dot(axis)+.5),
                     2*(rb.dot(-axis)+.5), 2*(pa-sign*pb),
                     2*(unit(x[ha]-x[a]).dot(axis)+.5),2*(unit(x[hb]-x[b]).dot(-axis)+.5)]
    rng=np.random.default_rng(12012026);best=None
    for n in range(starts):
        x0=np.zeros(len(rotors)) if n==0 else rng.uniform(-np.pi,np.pi,len(rotors))
        fit=least_squares(residual,x0,max_nfev=1000,ftol=1e-11,xtol=1e-11,gtol=1e-11)
        cost=float(np.linalg.norm(residual(fit.x)))
        change=float(np.linalg.norm(np.arctan2(np.sin(fit.x),np.cos(fit.x))))
        score=(cost>.005,cost if cost>.005 else change)
        if best is None or score<best[0]:best=score,rotated(fit.x),cost,fit.x
    _,candidate,cost,theta=best;after=measure(candidate)
    delta=np.linalg.norm(candidate-xyz,axis=1)
    require(float(delta[protected].max())==0.0, "Stereo construction changed backbone or alpha methyl")
    require(cost<.02 and after["actual_EZ"]==stereo and abs(after["bond_angstrom"]-1.34)<.005,
            "Declared E/Z sidechain construction did not converge; no MD will run")
    target_angle=0 if stereo=="Z" else 180
    require(abs(after["cis_deviation_deg"]-target_angle)<2, "Constructed alkene is not planar")
    moved=np.flatnonzero(delta>1e-8)
    allowed={int(row['Res1']),int(row['Res2'])}
    require(all(top.atoms[i].residue.idx+1 in allowed for i in moved), "Stereo construction changed another residue")
    return candidate, dict(expected_EZ=stereo,before=measure(xyz),after=after,residual_norm=cost,
                           protected_atom_indices_zero_based=protected,
                           protected_max_displacement_angstrom=float(delta[protected].max()),
                           moved_atom_indices_zero_based=[int(i) for i in moved],moved_atom_count=len(moved),
                           rotor_offsets_radians=theta.tolist(),starts=starts,
                           method="sidechain single-bond torsion assembly; no minimization/MD restraints")


def rebuild(config, manifest, build, output, top, prior_audit):
    import numpy as np
    import parmed as pmd
    spec=config['chemistry'];require(should_rebuild(spec,prior_audit), "Stereo rebuild is not justified by a pure E/Z failure")
    staple=spec['staple'];rows=[r for r in manifest['covalent_info'] if
                             {int(r['Res1']),int(r['Res2'])}==set(staple['positions']) and r['nBonds']==2]
    require(len(rows)==1, "Cannot uniquely resolve declared double crosslink for construction")
    original=Path(output)/'leap_original.inpcrd';shutil.copy2(Path(build)/'pep_vac.inpcrd',original)
    before=np.asarray(top.coordinates).copy();np.save(Path(output)/'leap_original_coordinates.npy',before)
    top_hash=sha256(Path(build)/'pep_vac.prmtop')
    candidate,report=construct_ps5(top,rows[0],staple['stereo'])
    generated=Path(output)/'constructed_stereo.rst7';top.coordinates=candidate;top.save(str(generated),format='rst7',overwrite=False)
    restored=pmd.load_file(str(Path(build)/'pep_vac.prmtop'),str(generated))
    require(np.max(np.abs(np.asarray(restored.coordinates)-candidate))<1e-7, "Construction coordinate serialization changed positions")
    require(sha256(Path(build)/'pep_vac.prmtop')==top_hash, "Stereo construction changed topology/parameters")
    shutil.copy2(generated,Path(build)/'pep_vac.inpcrd')
    report.update(status='EXPLICIT_STEREO_SIDECHAIN_CONSTRUCTION_PASS',trigger=prior_audit['errors'],
                  prmtop_sha256_unchanged=top_hash,original_LEaP_coordinates_sha256=sha256(original),
                  constructed_coordinates_sha256=sha256(generated),force_field_changes=False,
                  extra_MD_forces=False,post_MD_modification=False,rebuild_attempts=1)
    write_json(Path(output)/'STEREO_CONSTRUCTION.json',report)
    return restored,report
