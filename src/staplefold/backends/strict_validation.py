"""Independent registered-graph and ff14SB audit; does not edit any topology."""
import argparse, collections, hashlib, itertools, json, math, os
from pathlib import Path

import numpy as np
import parmed as pmd
from rdkit import Chem
from staplefold.stereo_geometry import checked_dihedral
from staplefold.template_protocol import validate_manifest_semantics
from staplefold.residue_contract import standard_ff14sb_candidates
from staplefold import chemistry, residue_contract, stereo_contract, stereo_geometry

def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def atomkey(a,mapping):
    pos=a.residue.idx+1
    return pos,mapping.get(f'{pos}:{a.name}',a.name)
def termtuple(t):return tuple(round(float(getattr(t,k)),6) for k in ['phi_k','per','phase','scee','scnb'])
def terms(t):return list(t) if isinstance(t,(list,pmd.DihedralTypeList)) else [t]
def lookup_terms(table,key):
    if key in table:return table[key]
    rev=key[::-1]
    if rev in table:return table[rev]
    matches=[]
    for k,v in table.items():
        if any(all(x=='X' or x==y for x,y in zip(k,t)) for t in [key,rev]):
            matches.append((sum(x!='X' for x in k),k,v))
    if not matches:return None
    matches.sort(key=lambda x:x[0],reverse=True)
    return matches[0][2]
def lookup_improper(table,key):
    outer=[key[0],key[1],key[3]];matches=[]
    options=[(p[0],p[1],key[2],p[2]) for p in itertools.permutations(outer)]
    for k,v in table.items():
        if any(all(x=='X' or x==y for x,y in zip(k,t)) for t in options):
            matches.append((sum(x!='X' for x in k),k,v))
    if not matches:return None
    matches.sort(key=lambda x:x[0],reverse=True)
    return matches[0][2]
def graph_molecule(spec):
    rw=Chem.RWMol()
    for a in spec['atoms']:
        atom=Chem.Atom(a['element'].title());atom.SetFormalCharge(a['formal_charge']);rw.AddAtom(atom)
    for b in spec['bonds']:
        rw.AddBond(*b['atoms'],{1:Chem.BondType.SINGLE,2:Chem.BondType.DOUBLE,3:Chem.BondType.TRIPLE}[b['order']])
    m=rw.GetMol();Chem.SanitizeMol(m)
    return m
def dihedral(coords,indices):
    return checked_dihedral(coords,indices)

def audit(config,prmtop,coordinates,manifest=None,amberhome=None,check_geometry=True):
    config=read(config) if isinstance(config,(str,Path)) else config
    spec=config.get('chemistry',config)
    manifest=read(manifest) if isinstance(manifest,(str,Path)) else manifest or {}
    audit_config=config
    if 'chemistry' not in config:
        staple=spec.get('staple',{})
        audit_config={'chemistry':spec,'peptide':{'crosslink':{
            'positions':staple.get('positions'),'atoms':staple.get('atoms'),
            'bond_order':staple.get('order'),'stereo':staple.get('stereo')}}}
    validate_manifest_semantics(audit_config,manifest)
    mapping=manifest.get('atom_name_map',{})
    if Path(coordinates).suffix=='.npy':
        top=pmd.load_file(str(prmtop));top.coordinates=np.load(coordinates)
    else:
        top=pmd.load_file(str(prmtop),xyz=str(coordinates))
    report=dict(status='PENDING',prmtop=str(prmtop),prmtop_sha256=sha(prmtop),coordinates=str(coordinates),coordinates_sha256=sha(coordinates),checks={},errors=[],warnings=[])
    report['stereo_reference_sha256']=stereo_contract.stereo_reference_sha256(spec)
    report['validator_source_files']={str(Path(p).resolve()):sha(p) for p in
        [__file__,Path(validate_manifest_semantics.__code__.co_filename),
         chemistry.__file__,residue_contract.__file__,stereo_contract.__file__,stereo_geometry.__file__]}
    checks=report['checks'];errors=report['errors'];warnings=report['warnings']
    expected={(a['residue'],a['name']):a for a in spec['atoms']}
    actual={};duplicate=[]
    for a in top.atoms:
        if a.atomic_number<=1:continue
        k=atomkey(a,mapping)
        if k in actual:duplicate.append(k)
        actual[k]=a
    checks['heavy_atoms']=dict(expected=len(expected),actual=len(actual),missing=sorted(set(expected)-set(actual)),extra=sorted(set(actual)-set(expected)),duplicate=duplicate)
    if set(expected)!=set(actual) or duplicate:errors.append('HEAVY_ATOM_IDENTITIES_DIFFER')
    indices={k:v['index'] for k,v in expected.items()}
    expected_edges={tuple(sorted(b['atoms'])) for b in spec['bonds']}
    actual_edges=set();unmapped_edges=[]
    for b in top.bonds:
        if min(b.atom1.atomic_number,b.atom2.atomic_number)<=1:continue
        keys=[atomkey(a,mapping) for a in [b.atom1,b.atom2]]
        if not all(k in indices for k in keys):unmapped_edges.append(keys);continue
        actual_edges.add(tuple(sorted(indices[k] for k in keys)))
    checks['heavy_graph']=dict(expected_bonds=len(expected_edges),actual_bonds=len(actual_edges),missing=sorted(expected_edges-actual_edges),extra=sorted(actual_edges-expected_edges),unmapped=unmapped_edges,bond_order_note='Amber prmtop does not preserve chemical bond order; expected order comes from registered graph and must be reconciled with preparation provenance')
    if expected_edges!=actual_edges or unmapped_edges:errors.append('HEAVY_BOND_GRAPH_DIFFERS')
    element_bad=[]
    for k in set(expected)&set(actual):
        want=Chem.GetPeriodicTable().GetAtomicNumber(expected[k]['element'].title())
        if actual[k].atomic_number!=want:element_bad.append(k)
    checks['elements_mismatched']=element_bad
    if element_bad:errors.append('ELEMENT_IDENTITIES_DIFFER')
    total_charge=sum(float(a.charge) for a in top.atoms)
    checks['charge']=dict(expected=spec['net_charge'],actual=total_charge,residual=total_charge-spec['net_charge'])
    if not math.isfinite(total_charge) or abs(total_charge-spec['net_charge'])>.005:errors.append('NET_CHARGE_DIFFERS')
    bad_bonds=[i for i,b in enumerate(top.bonds) if b.type is None or not math.isfinite(b.type.k) or b.type.k<=0 or b.type.req<=0]
    bad_angles=[i for i,a in enumerate(top.angles) if a.type is None or not math.isfinite(a.type.k) or a.type.k<=0]
    bad_dihedrals=[i for i,d in enumerate(top.dihedrals) if d.type is None or any(not all(math.isfinite(x) for x in termtuple(t)) for t in terms(d.type))]
    bad_atoms=[a.idx for a in top.atoms if a.mass<=0 or not all(math.isfinite(float(x)) for x in [a.charge,a.epsilon,a.rmin,a.mass]) or a.epsilon<0 or a.rmin<0]
    checks['physical_parameters']=dict(bonds=len(top.bonds),angles=len(top.angles),dihedrals=len(top.dihedrals),bad_bonds=bad_bonds,bad_angles=bad_angles,bad_dihedrals=bad_dihedrals,bad_atoms=bad_atoms,zero_torsion_note='Zero Fourier terms may be legitimate ff14SB terms; missing and nonfinite terms are rejected')
    if any([bad_bonds,bad_angles,bad_dihedrals,bad_atoms]):errors.append('MISSING_OR_INVALID_PHYSICAL_PARAMETERS')
    if set(expected)==set(actual) and not element_bad:
        m=graph_molecule(spec);mh=Chem.AddHs(m)
        expected_h={i:sum(n.GetAtomicNum()==1 for n in mh.GetAtomWithIdx(i).GetNeighbors()) for i in range(len(expected))}
        mismatches=[]
        for k,row in expected.items():
            have=sum(a.atomic_number==1 for a in actual[k].bond_partners);want=expected_h[row['index']]
            if have!=want:mismatches.append(dict(residue=k[0],atom=k[1],expected_h=want,actual_h=have))
        checks['hydrogen_protonation_mismatches']=mismatches
        if mismatches:errors.append('HYDROGEN_PROTONATION_DIFFERS')
        xyz=np.asarray(top.coordinates)
        if not np.isfinite(xyz).all():errors.append('NONFINITE_COORDINATES')
        original=np.asarray([xyz[actual[(a['residue'],a['name'])].idx] for a in spec['atoms']])
        conf=Chem.Conformer(len(original))
        for i,x in enumerate(original):conf.SetAtomPosition(i,x)
        m.AddConformer(conf)
        Chem.AssignAtomChiralTagsFromStructure(m,replaceExistingTags=True)
        Chem.AssignStereochemistry(m,cleanIt=True,force=True)
        wrong=[]
        for row in spec['atoms']:
            if row['stereo'] in ['R','S']:
                a=m.GetAtomWithIdx(row['index']);found=a.GetProp('_CIPCode') if a.HasProp('_CIPCode') else None
                if found!=row['stereo']:wrong.append(dict(residue=row['residue'],atom=row['name'],expected=row['stereo'],actual=found))
        checks['chirality_mismatches']=wrong
        if wrong and check_geometry:errors.append('CHIRALITY_DIFFERS')
        staple=spec['staple'];i,j=[indices[(p,n)] for p,n in zip(staple['positions'],staple['atoms'])]
        a1=actual[(staple['positions'][0],staple['atoms'][0])];a2=actual[(staple['positions'][1],staple['atoms'][1])]
        cross=next((b for b in top.bonds if {b.atom1.idx,b.atom2.idx}=={a1.idx,a2.idx}),None)
        info=dict(endpoints=list(zip(staple['positions'],staple['atoms'])),expected_order=staple['order'],distance_A=float(np.linalg.norm(original[i]-original[j])))
        if cross and cross.type:info.update(force_constant=cross.type.k,equilibrium_A=cross.type.req)
        proper=[d for d in top.dihedrals if not d.improper and {d.atom2.idx,d.atom3.idx}=={a1.idx,a2.idx}]
        info['central_proper_torsions']=len(proper)
        info['nonzero_central_terms']=sum(t.phi_k>0 for d in proper for t in terms(d.type))
        if not cross:errors.append('STAPLE_BOND_ABSENT')
        if staple['order']==2:
            n1,n2=staple['stereo_neighbors']
            try:
                angle=dihedral(original,[n1,i,j,n2]);actual_ez='E' if abs(angle)>90 else 'Z'
                info.update(torsion_deg=angle,expected_EZ=staple['stereo'],actual_EZ=actual_ez)
                if actual_ez!=staple['stereo'] and check_geometry:errors.append('STAPLE_EZ_DIFFERS')
            except ValueError as exc:
                info.update(torsion_deg=None,expected_EZ=staple['stereo'],actual_EZ=None,geometry_error=str(exc))
                errors.append('STAPLE_EZ_GEOMETRY_UNDEFINED')
            if not info['nonzero_central_terms']:errors.append('DOUBLE_BRIDGE_HAS_NO_TORSION_BARRIER')
        checks['staple']=info
        bond_deviations=[]
        for b in top.bonds:
            if min(b.atom1.atomic_number,b.atom2.atomic_number)>1 and b.type:
                deviation=abs(float(np.linalg.norm(xyz[b.atom1.idx]-xyz[b.atom2.idx]))-b.type.req)
                bond_deviations.append(deviation)
        checks['geometry']=dict(heavy_bond_max_deviation_A=max(bond_deviations,default=0),coordinates_finite=bool(np.isfinite(xyz).all()))
        if check_geometry and max(bond_deviations,default=0)>.3:errors.append('HEAVY_BOND_DEVIATION_ABOVE_0.3A')
    ah=Path(amberhome or os.environ.get('AMBERHOME',''))
    pmd.amber.AMBERHOME=str(ah)
    baseline=pmd.amber.AmberParameterSet.from_leaprc(str(ah/'dat/leap/cmd/leaprc.protein.ff14SB'))
    candidates=standard_ff14sb_candidates(spec,manifest,[r.name for r in top.residues])
    # LEaP keeps PDB residue names such as ALA/SER for uncapped terminal
    # residues although it applies NALA/CSER library parameters. Select that
    # actual terminal library only when its complete atom set matches; never
    # add a cap or change protonation to make a comparison pass.
    library_names={}
    changes=[];tested=collections.Counter()
    for r in top.residues:
        if r.idx not in candidates:continue
        have={a.name for a in r.atoms}
        name=next((n for n in candidates[r.idx] if n in baseline.residues
                   and have=={a.name for a in baseline.residues[n].atoms}),None)
        if name is None:
            changes.append(dict(kind='standard_library_identity_or_atoms_missing',residue=r.idx+1,
                                resname=r.name,expected_libraries=list(candidates[r.idx])))
            continue
        library_names[r.idx]=name
    standard=set(candidates)
    for r in top.residues:
        if r.idx not in library_names:continue
        lib={a.name:a for a in baseline.residues[library_names[r.idx]].atoms}
        for a in r.atoms:
            if a.name not in lib:
                changes.append(dict(kind='library_atom_missing',residue=r.idx+1,resname=r.name,atom=a.name));continue
            ref=lib[a.name];tested['library_atoms']+=1
            if a.type!=ref.type or abs(a.charge-ref.charge)>1e-5:
                changes.append(dict(kind='type_or_charge',residue=r.idx+1,resname=r.name,atom=a.name,actual=[a.type,a.charge],expected=[ref.type,ref.charge]))
            lj=baseline.atom_types.get(a.type)
            if lj and lj.epsilon is not None and lj.rmin is not None:
                tested['atom_LJ']+=1
                if max(abs(a.epsilon-lj.epsilon),abs(a.rmin-lj.rmin))>1e-5:
                    changes.append(dict(kind='LJ_override',residue=r.idx+1,resname=r.name,atom=a.name,actual=[a.epsilon,a.rmin],expected=[lj.epsilon,lj.rmin]))
    for b in top.bonds:
        if all(a.residue.idx in standard for a in [b.atom1,b.atom2]):
            key=tuple(a.type for a in [b.atom1,b.atom2]);ref=baseline.bond_types.get(key)
            if ref and b.type:
                tested['bonds']+=1
                if max(abs(ref.k-b.type.k),abs(ref.req-b.type.req))>1e-5:changes.append(dict(kind='bond_override',atoms=[b.atom1.idx,b.atom2.idx],types=key))
    for a in top.angles:
        ats=[a.atom1,a.atom2,a.atom3]
        if all(x.residue.idx in standard for x in ats):
            key=tuple(x.type for x in ats);ref=baseline.angle_types.get(key)
            if ref and a.type:
                tested['angles']+=1
                if abs(ref.k-a.type.k)>1e-5 or abs(ref.theteq-a.type.theteq)>1e-4:changes.append(dict(kind='angle_override',atoms=[x.idx for x in ats],types=key))
    grouped=collections.defaultdict(list)
    for d in top.dihedrals:
        ats=[d.atom1,d.atom2,d.atom3,d.atom4]
        if not d.improper and all(a.residue.idx in standard for a in ats):
            ids=tuple(a.idx for a in ats);key=min(ids,ids[::-1]);grouped[key].extend(terms(d.type))
    for ids,ts in grouped.items():
        key=tuple(top.atoms[i].type for i in ids);ref=lookup_terms(baseline.dihedral_types,key)
        if ref:
            tested['proper_dihedral_groups']+=1
            have=sorted(termtuple(t) for t in ts);want=sorted(termtuple(t) for t in terms(ref))
            if len(have)!=len(want) or not np.allclose(have,want,atol=1e-4,rtol=0):changes.append(dict(kind='proper_dihedral_override',atoms=ids,types=key,actual=have,expected=want))
    for d in top.dihedrals:
        ats=[d.atom1,d.atom2,d.atom3,d.atom4]
        if d.improper and all(a.residue.idx in standard for a in ats):
            key=tuple(a.type for a in ats);ref=lookup_improper(baseline.improper_periodic_types,key)
            if ref:
                tested['improper_dihedrals']+=1
                have=sorted(termtuple(t)[:3] for t in terms(d.type));want=sorted(termtuple(t)[:3] for t in terms(ref))
                if len(have)!=len(want) or not np.allclose(have,want,atol=1e-4,rtol=0):changes.append(dict(kind='improper_dihedral_override',atoms=[a.idx for a in ats],types=key,actual=have,expected=want))
    checks['ff14SB_standard_residue_preservation']=dict(expected_standard_residues=len(candidates),standard_residues=len(library_names),library_names={str(i+1):n for i,n in library_names.items()},tested=dict(tested),changes=changes)
    if changes:errors.append('STANDARD_FF14SB_PARAMETERS_CHANGED')
    report['status']='PASS' if not errors else 'FAIL'
    return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--config',required=True);ap.add_argument('--prmtop',required=True);ap.add_argument('--coordinates',required=True);ap.add_argument('--manifest');ap.add_argument('--amberhome');ap.add_argument('--output',required=True);ap.add_argument('--skip-geometry',action='store_true');a=ap.parse_args()
    report=audit(a.config,a.prmtop,a.coordinates,a.manifest,a.amberhome,not a.skip_geometry)
    Path(a.output).write_text(json.dumps(report,indent=2))
    print(json.dumps(dict(status=report['status'],errors=report['errors'],warnings=report['warnings'],output=a.output)))
    raise SystemExit(0 if report['status']=='PASS' else 1)
