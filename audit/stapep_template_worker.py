"""Sequence -> StaPep/ESMFold -> reference-matched Amber -> 1 ns -> checked template.

The distribution contains parameter/topology references, never starting coordinates.
Work is dispatched by the independent cluster controller. Existing case attempts are preserved.
"""
import argparse
import ast
import collections
import csv
import gc
import shutil
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
STEPS, INTERVAL = 500000, 100
CSV_SHA = '8260cd015d2a75267c21e79eec522fc80bcd7ecc15e84e4535c1d84bad92cb58'

def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8'))

def dump(p, data):
    p = Path(p)
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')
    os.replace(tmp, p)

def verify_bundle(root):
    manifest=read(HERE/'manifest.json')
    assert digest(__file__)==read(HERE/'campaign_seal.json')['files']['worker_anygpu.py'], 'GPU_RUNNER_CHANGED'
    for name,expected in manifest['files'].items():
        assert digest(HERE/name)==expected, ('INPUT_CODE_CHANGED',name)
    assert len(manifest['cases'])==manifest['case_count']==6248
    return manifest


def atomkey(atom):
    return (atom.residue.idx, atom.residue.name, atom.name)

def canonical_topology(top):
    """Compare physical atom and bonded parameters independent of atom ordering."""
    atoms = {}
    for a in top.atoms:
        key = atomkey(a)
        assert key not in atoms, ('duplicate_atom',key)
        vals = [round(float(getattr(a,n)),6) for n in
                ['mass','charge','rmin','epsilon','rmin_14','epsilon_14','solvent_radius','screen']]
        atoms[key] = (a.type, a.atomic_number, *vals)
    terms = collections.Counter()
    for attr, count, props in [('bonds',2,['k','req']),('angles',3,['k','theteq']),
                               ('dihedrals',4,['phi_k','per','phase','scee','scnb'])]:
        for term in getattr(top,attr):
            assert term.type is not None, ('untyped',attr)
            keys = tuple(atomkey(getattr(term,'atom'+str(i))) for i in range(1,count+1))
            keys = min(keys,keys[::-1])
            types = list(term.type) if isinstance(term.type,list) else [term.type]
            for typ in types:
                if attr == 'dihedrals' and float(typ.phi_k) == 0.0:
                    continue
                values = tuple(round(float(getattr(typ,p)),6) for p in props)
                terms[(attr,bool(getattr(term,'improper',False)),keys,values)] += 1
    return atoms,terms

def compare_topologies(top, ref, out):
    import numpy as np
    from openmm import app, unit
    a,ta = canonical_topology(top)
    b,tb = canonical_topology(ref)
    differences = []
    if a != b:
        for key in sorted(set(a)|set(b)):
            if a.get(key) != b.get(key):
                differences.append(['atom',key,a.get(key),b.get(key)])
    for value,count in (ta-tb).items(): differences.append(['extra_term',str(value),count])
    for value,count in (tb-ta).items(): differences.append(['missing_term',str(value),count])
    assert len(top.residues) == len(ref.residues)
    topmap = {atomkey(a):a for a in top.atoms}
    refmap = {atomkey(a):a for a in ref.atoms}
    if not differences:
        # Full type-pair LJ matrix, including any pair-specific overrides.
        reps = {}
        for k,a0 in topmap.items(): reps.setdefault((a0.nb_idx,refmap[k].nb_idx),k)
        def lj(t,x,y):
            n=t.ptr('ntypes')
            idx=t.parm_data['NONBONDED_PARM_INDEX'][n*(x.nb_idx-1)+y.nb_idx-1]-1
            assert idx >= 0
            return [t.parm_data['LENNARD_JONES_ACOEF'][idx],t.parm_data['LENNARD_JONES_BCOEF'][idx]]
        for x in reps.values():
            for y in reps.values():
                if not np.allclose(lj(top,topmap[x],topmap[y]),lj(ref,refmap[x],refmap[y]),atol=1e-5,rtol=1e-6):
                    differences.append(['LJ_pair',x,y])
        def exceptions(t):
            system=t.createSystem(constraints=app.HBonds)
            force=next(f for f in system.getForces() if f.__class__.__name__=='NonbondedForce')
            data={}
            for i in range(force.getNumExceptions()):
                x,y,q,s,e=force.getExceptionParameters(i)
                key=tuple(sorted([atomkey(t.atoms[x]),atomkey(t.atoms[y])]))
                data[key]=[q.value_in_unit(unit.elementary_charge**2),s.value_in_unit(unit.nanometer),e.value_in_unit(unit.kilojoule_per_mole)]
            return data
        ea,eb=exceptions(top),exceptions(ref)
        for k in set(ea)|set(eb):
            if k not in ea or k not in eb or not np.allclose(ea.get(k,[]),eb.get(k,[]),atol=1e-6,rtol=1e-6):
                differences.append(['nonbonded_exception',k])
    dump(out/'topology_comparison.json', {'status':'PASS' if not differences else 'HELD',
         'atoms':len(top.atoms),'residues':len(top.residues),'reference_scope':'same selected sequence and original parameter assets',
         'differences':differences})
    assert not differences, ('REFERENCE_TOPOLOGY_MISMATCH',differences[:3])
    return [topmap[atomkey(a)].idx for a in ref.atoms]

def rewrite_leap(text, case):
    """Pin all PREPIN/FRCMOD loads and declare exactly the supplied crosslink."""
    p1,p2 = case['sites']; n1,n2 = case['endpoint_atoms']
    expected = f'bond pep.{p1}.{n1} pep.{p2}.{n2}'
    output=[]; found=0; stopped=False
    for line in text.splitlines():
        stripped=line.strip()
        if stripped.lower().startswith('solvatebox '):
            stopped=True
            break
        if stripped.startswith(('loadAmberPrep ','loadAmberParams ')):
            cmd,filename = stripped.split(maxsplit=1)
            dest=HERE/'parameters'/Path(filename).name
            assert dest.is_file(), ('unpackaged_parameter',filename)
            output.append(cmd+' '+str(dest))
        elif stripped.startswith('bond pep.'):
            assert stripped==expected, ('unexpected_crosslink_command',stripped,expected)
            found += 1
            output.append(expected + (' D' if case['bond_order']==2 else ' S'))
        else:
            output.append(line)
    assert found==1 and stopped, ('unexpected_StaPep_LEaP_layout',found,stopped)
    identity=read(HERE/'references'/case['case_id']/'identity.json')
    ss=['bond pep.%d.SG pep.%d.SG'%tuple(pair) for pair in identity['disulfides']]
    index=next(i for i,line in enumerate(output) if line.startswith('saveAmberParm'))
    output[index:index]=ss
    return '\n'.join(output+['quit',''])

def setup_esm(model_arg, out):
    import numpy as np
    import torch
    from transformers import EsmForProteinFolding
    import stapep.esmfold as esm
    assert torch.cuda.is_available(), 'ESMFOLD_CUDA_UNAVAILABLE'
    if model_arg:
        candidates=[model_arg]
    else:
        candidates=[]
        source=Path(esm.__file__).read_text(encoding='utf-8')
        for node in ast.walk(ast.parse(source)):
            if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr=='from_pretrained' and node.args:
                value=node.args[0]
                if isinstance(value,ast.Constant) and isinstance(value.value,str):
                    if 'esmfold' in value.value.lower() or Path(value.value).is_dir():
                        candidates.append(value.value)
        candidates=list(dict.fromkeys(candidates+['facebook/esmfold_v1']))
    model=None; failures=[]
    for candidate in candidates:
        try:
            model=EsmForProteinFolding.from_pretrained(candidate,low_cpu_mem_usage=True,local_files_only=True)
            selected=candidate
            break
        except (OSError,ValueError) as exc:
            failures.append({'path':candidate,'error':str(exc)[:1000]})
    dump(out/'esmfold_model.json',{'candidates':candidates,'failures':failures,'selected':selected if model is not None else None})
    if model is None:
        raise RuntimeError('LOCAL_ESMFOLD_WEIGHTS_NOT_FOUND; see esmfold_model.json; use --model /absolute/path/to/esmfold_v1')
    model.esm=model.esm.float()
    model=model.to('cuda').eval()
    model.trunk.set_chunk_size(64)
    def predict(seq,**kwargs):
        with torch.no_grad():
            result=model.infer_pdb(seq)
        (out/'esmfold_input.txt').write_text(seq+'\n',encoding='ascii')
        (out/'esmfold_raw.pdb').write_text(result,encoding='ascii')
        return result
    esm.predict_pdb=predict
    return esm,model

def angle(x,ids):
    import numpy as np
    a=x[:,ids[0]]-x[:,ids[1]]; b=x[:,ids[2]]-x[:,ids[1]]
    return np.degrees(np.arccos(np.clip(np.sum(a*b,axis=-1)/(np.linalg.norm(a,axis=-1)*np.linalg.norm(b,axis=-1)),-1,1)))

def dihedral(x,ids):
    import numpy as np
    p=x[:,ids];b0=-(p[:,1]-p[:,0]);b1=p[:,2]-p[:,1];b2=p[:,3]-p[:,2]
    b1=b1/np.linalg.norm(b1,axis=1)[:,None]
    v=b0-np.sum(b0*b1,axis=1)[:,None]*b1;w=b2-np.sum(b2*b1,axis=1)[:,None]*b1
    return np.degrees(np.arctan2(np.sum(np.cross(b1,v)*w,axis=1),np.sum(v*w,axis=1)))

def geometry(x, spec):
    """Coordinates must have reference atom order. Evaluate every supplied frame."""
    import numpy as np
    x=np.asarray(x)
    assert np.isfinite(x).all(), 'NONFINITE_COORDINATES'
    result={}
    deviations=[]
    for a,b,req in spec['heavy_bonds']:
        deviations.append(abs(np.linalg.norm(x[:,a]-x[:,b],axis=1)-req))
    result['heavy_bond_max_A']=float(np.max(deviations))
    deviations=[abs(angle(x,a['indices'])-a['theteq']) for a in spec['local_angles']]
    result['local_angle_max_deg']=float(np.max(deviations))
    result['wrong_chirality']=[]
    for c in spec['chirality']:
        p=x[:,c['indices']]
        vol=np.linalg.det(p[:,:3]-p[:,3,None,:])
        if np.any(vol*c['sign'] <= 0): result['wrong_chirality'].append(c['label'])
    e1,e2=spec['endpoint_indices']
    distances=np.linalg.norm(x[:,e1]-x[:,e2],axis=1)
    result['crosslink_distance_min_A']=float(distances.min())
    result['crosslink_distance_max_A']=float(distances.max())
    if spec.get('alkene_torsion'):
        tors=dihedral(x,spec['alkene_torsion'])
        result['alkene_planarity_max_deg']=float(np.minimum(abs(tors),180-abs(tors)).max())
        is_e=abs(tors)>90
        result['alkene_EZ_first']='E' if is_e[0] else 'Z'
        result['alkene_EZ_last']='E' if is_e[-1] else 'Z'
        result['alkene_basin_flips']=int(np.sum(is_e[1:]!=is_e[:-1]))
    result['guanidine_plane_max_A']=0.0
    for ids in spec['guanidine_planes']:
        p=x[:,ids];p=p-p.mean(axis=1)[:,None,:]
        _,_,v=np.linalg.svd(p)
        dev=np.max(abs(np.sum(p*v[:,-1,None,:],axis=2)))
        result['guanidine_plane_max_A']=max(result['guanidine_plane_max_A'],float(dev))
    overlap=0.0
    for offset in range(0,len(spec['nonbonded_pairs']),200):
        pairs=np.asarray(spec['nonbonded_pairs'][offset:offset+200])
        a=pairs[:,0].astype(int);b=pairs[:,1].astype(int)
        values=pairs[:,2]-np.linalg.norm(x[:,a]-x[:,b],axis=2)
        overlap=max(overlap,float(values.max()))
    result['nonbonded_overlap_max_A']=overlap
    return result

def issues(metrics, final=False):
    result=[]
    limits={'heavy_bond_max_A':0.1 if final else 0.2,
            'local_angle_max_deg':20 if final else 40,
            'alkene_planarity_max_deg':15 if final else 30,
            'guanidine_plane_max_A':0.1 if final else 0.2,
            'nonbonded_overlap_max_A':0.6}
    for key,limit in limits.items():
        if metrics.get(key,0)>limit: result.append(key)
    if metrics['wrong_chirality']: result.append('chirality_mismatch')
    if metrics.get('alkene_basin_flips',0): result.append('alkene_basin_flip')
    return result

def nearest_frame(x, ca, start):
    import numpy as np
    reference=x[start,ca].astype(float);reference-=reference.mean(axis=0)
    aligned=[]
    for frame in x[start:]:
        points=frame[ca].astype(float);points-=points.mean(axis=0)
        u,_,v=np.linalg.svd(points.T@reference)
        rotation=u@np.diag([1,1,np.linalg.det(u@v)])@v
        aligned.append(points@rotation)
    aligned=np.asarray(aligned);mean=aligned.mean(axis=0)
    return int(np.argmin(np.sum((aligned-mean)**2,axis=(1,2))))+start

class ArrayReporter:
    def __init__(self,path,natoms,resume_step=0):
        import numpy as np
        self.path=path;self.count=resume_step//INTERVAL
        self.xyz=np.lib.format.open_memmap(path/'trajectory_A.npy',mode='r+' if resume_step else 'w+',dtype='float32',shape=(STEPS//INTERVAL,natoms,3))
        if resume_step:
            with (path/'energy.csv').open(newline='') as f: rows=list(csv.reader(f))
            rows=rows[:self.count+1]
            assert len(rows)==self.count+1 and int(rows[-1][0])==resume_step
            with (path/'energy.csv').open('w',newline='') as f:csv.writer(f).writerows(rows)
        self.energy=(path/'energy.csv').open('a' if resume_step else 'w',newline='')
        self.writer=csv.writer(self.energy)
        if not resume_step:self.writer.writerow(['step','potential_kJ_mol','kinetic_kJ_mol'])
    def describeNextReport(self,simulation):
        return (INTERVAL-simulation.currentStep%INTERVAL,True,False,False,True,False)
    def report(self,simulation,state):
        import numpy as np
        from openmm import unit
        xyz=np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
        ep=state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        ek=state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
        assert np.isfinite(xyz).all() and np.isfinite([ep,ek]).all(), 'NONFINITE_MD_STATE'
        self.xyz[self.count]=xyz;self.count+=1
        self.writer.writerow([simulation.currentStep,ep,ek]);self.energy.flush()
        if self.count%100==0:
            self.xyz.flush()
            dump(self.path/'progress.json',{'step':simulation.currentStep,'frames':self.count,'expected_steps':STEPS})
        if simulation.currentStep%50000==0:
            self.xyz.flush()
            checkpoint=self.path/'checkpoints'/('%09d'%simulation.currentStep)
            checkpoint.mkdir(parents=True,exist_ok=True)
            simulation.saveCheckpoint(str(checkpoint/'state.chk'))
            simulation.saveState(str(checkpoint/'state.xml'))
            dump(checkpoint/'record.json',{'step':simulation.currentStep,'frames':self.count,
                'files':{n:digest(checkpoint/n) for n in ['state.chk','state.xml']}})

    def close(self):
        self.xyz.flush();self.energy.close()

def one(case, root, out, model_arg):
    import numpy as np
    import pandas as pd
    import parmed as pmd
    import torch
    import openmm as mm
    from openmm import app,unit
    from stapep.molecular_dynamics import PrepareProt,Simulation
    import stapep.molecular_dynamics as md
    state={'case_id':case['case_id'],'status':'STARTED','stage':'initialization',
           'runner_sha256':digest(__file__),'manifest_sha256':digest(HERE/'manifest.json'),
           'scope':'de novo sequence-based computational template; geometry checks do not establish experimental accuracy'}
    dump(out/'run.json',state)
    try:
        from reference import ensure_reference
        state['stage']='independent_sequence_reference';dump(out/'run.json',state)
        ensure_reference(case)
        receipt=read(HERE/'references'/case['case_id']/'reference_receipt.json')
        for n,d in receipt['files'].items():assert digest(HERE/'references'/case['case_id']/n)==d
        assert digest(case['source_peptide_topology'])==case['source_peptide_topology_sha256']
        source_audit=out/'source_topology_audit';source_audit.mkdir(exist_ok=True)
        compare_topologies(pmd.load_file(case['source_peptide_topology']),pmd.load_file(str(HERE/'references'/case['case_id']/'pep_vac.prmtop')),source_audit)
        assert digest(Path(md.__file__)) == 'c8df2231b46619c310d55f615bc55e877491061bda5771fca1edb48cb5af3386', 'STAPEP_SOURCE_CHANGED'
        seed=20261015+int(hashlib.sha256(case['case_id'].encode()).hexdigest()[:6],16)
        torch.manual_seed(seed);np.random.seed(seed)
        dump(out/'case.json',case)
        reuse=False
        if (out/'build/pep_vac.prmtop').exists() and (out/'topology_comparison.json').exists():
            build=out/'build'
        else:
            state['stage']='ESMFold';dump(out/'run.json',state)
            esm,model=setup_esm(model_arg,out)
            build=out/'build';build.mkdir()
            extra=cov=None
            if case['group']=='G0':
                extra={n:(str(HERE/'parameters'/(n+'.prepin')),str(HERE/'parameters'/('frcmod.'+n))) for n in ['ORA','ORB']}
                cov=pd.DataFrame([{'Res1':case['sites'][0],'Atom1':'C9','Res2':case['sites'][1],'Atom2':'C2','nBonds':1,'Frcmod':str(HERE/'parameters/frcmod.ORA_ORB')}])
            pp=PrepareProt(case['sequence'],str(build),method='alphafold',additional_residues=extra,covalent_info=cov)
            generated=Path(pp._gen_tleap_file(additional_residues=extra,covalent_info=cov,local=True))
            raw=generated.read_text();(build/'tleap_stapep_original.in').write_text(raw)
            generated.write_text(rewrite_leap(raw,case))
            modelpdb=build/'model.pdb'
            lines=[]
            identity=read(HERE/'references'/case['case_id']/'identity.json')
            for line in modelpdb.read_text().splitlines():
                if line.startswith(('ATOM  ','HETATM')):
                    ri=int(line[22:26])-1
                    line=line[:17]+identity['residue_names'][ri]+line[20:]
                if line.startswith(('ATOM  ','HETATM')) and line[17:20]=='HIS':
                    line=line[:17]+'HIE'+line[20:]
                lines.append(line)
            modelpdb.write_text('\n'.join(lines)+'\n')
            # Release the sequence model before MD uses the GPU.
            esm.predict_pdb=None
            del model,pp;gc.collect();torch.cuda.empty_cache()
            state['stage']='Amber_topology';dump(out/'run.json',state)
            with (out/'tleap.log').open('w') as log:
                subprocess.run([str(Path(os.environ['AMBERHOME'])/'bin/tleap'),'-f','tleap.in'],cwd=build,stdout=log,stderr=subprocess.STDOUT,check=True)
            logtext=(out/'tleap.log').read_text(errors='replace')
            assert re.search(r'Errors\s*=\s*0\b',logtext), 'TLEAP_REPORTED_ERRORS'
        top=pmd.load_file(str(build/'pep_vac.prmtop'),xyz=str(build/'pep_vac.inpcrd'))
        ref=pmd.load_file(str(HERE/'references'/case['case_id']/'pep_vac.prmtop'))
        remap=compare_topologies(top,ref,out)
        spec=read(HERE/'references'/case['case_id']/'geometry_spec.json')
        reuse_md=False
        if not reuse_md:
            engine=Simulation(str(out))
            engine.nsteps=STEPS
            engine.system=top.createSystem(implicitSolvent=app.OBC2,soluteDielectric=1,solventDielectric=78.5,constraints=app.HBonds)
            engine.integrator=mm.LangevinMiddleIntegrator(300*unit.kelvin,1/unit.picosecond,2*unit.femtoseconds)
            engine.integrator.setRandomNumberSeed(seed)
            engine.integrator.setConstraintTolerance(1e-6)
            engine.platform=mm.Platform.getPlatformByName('CUDA')
            engine.sim=app.Simulation(top.topology,engine.system,engine.integrator,engine.platform,{'Precision':'double','DeviceIndex':'0'})
            engine.sim.context.setPositions(top.positions)
            (out/'system.xml').write_text(mm.XmlSerializer.serialize(engine.system))
            state['stage']='minimization';dump(out/'run.json',state)
            if (out/'minimized_state.xml').exists():
                engine.sim.loadState(str(out/'minimized_state.xml'))
                initial=read(out/'minimized_geometry.json')
                assert not issues(initial,True)
            else:
                engine.sim.context.setPositions(guided_positions(sys.modules[__name__],top,engine.system,spec,remap,out))
                engine.minimize()
                minimized=engine.sim.context.getState(getPositions=True,getEnergy=True)
                assert np.isfinite(minimized.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
                coords=np.asarray(minimized.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
                initial=geometry(coords[None,remap,:],spec)
                dump(out/'minimized_geometry.json',initial)
                assert initial.get('alkene_EZ_first')==spec.get('expected_alkene_EZ'), 'EXPECTED_SOURCE_EZ_CONFIGURATION'
                assert not issues(initial,final=True), ('MINIMIZATION_GEOMETRY_HELD',issues(initial,True))
                engine.sim.saveState(str(out/'minimized_state.xml'))
            resume_step=0
            saved=sorted((out/'checkpoints').glob('*/record.json'))
            if saved:
                record=read(saved[-1]);directory=saved[-1].parent
                for n,h in record['files'].items():assert digest(directory/n)==h
                try:
                    engine.sim.loadCheckpoint(str(directory/'state.chk'))
                    continuation='binary_checkpoint'
                except Exception:
                    engine.sim.loadState(str(directory/'state.xml'))
                    continuation='portable_state_reseeded_velocities_rng'
                resume_step=record['step']
                assert engine.sim.currentStep==resume_step and resume_step%INTERVAL==0
                dump(out/'resume.json',{'step':resume_step,'method':continuation,'checkpoint_record':str(saved[-1])})
            recorder=ArrayReporter(out,len(top.atoms),resume_step)
            engine.sim.reporters.append(recorder)
            if not resume_step:engine.sim.context.setVelocitiesToTemperature(300*unit.kelvin,seed+1)
            state['stage']='MD';dump(out/'run.json',state)
            try:
                engine.sim.step(STEPS-engine.sim.currentStep)
            finally:
                recorder.close()
            assert engine.sim.currentStep==STEPS and recorder.count==STEPS//INTERVAL
            engine.sim.saveState(str(out/'final_state.xml'))
        state['stage']='trajectory_QC';dump(out/'run.json',state)
        trajectory=np.load(out/'trajectory_A.npy',mmap_mode='r')
        assert trajectory.shape==(5000,len(top.atoms),3)
        with (out/'energy.csv').open(newline='') as f: energies=list(csv.DictReader(f))
        assert len(energies)==5000 and int(energies[-1]['step'])==STEPS
        assert all(np.isfinite([float(r['potential_kJ_mol']),float(r['kinetic_kJ_mol'])]).all() for r in energies)
        xyz=trajectory[:,remap,:]
        trajectory_metrics=geometry(xyz,spec)
        decision=temporal_qc(xyz,spec,out)
        hold=decision['hold_reasons']
        dump(out/'trajectory_qc.json',{'status':'PASS' if not hold else 'HELD','frames':5000,'metrics':trajectory_metrics,'hold_reasons':hold})
        trajectory_hold=list(hold)
        assert not any(k in hold for k in ['chirality_mismatch','alkene_basin_flip']), ('CHEMISTRY_HELD',hold)
        ca=[a.idx for a in ref.atoms if a.name=='CA']
        frame=nearest_frame(xyz,ca,start=1000)
        before=geometry(xyz[frame:frame+1],spec)
        if not reuse_md:
            del engine
            gc.collect()
        # Relax an actual representative frame in the exact production potential.
        system=mm.XmlSerializer.deserialize((out/'system.xml').read_text())
        integrator=mm.VerletIntegrator(1*unit.femtoseconds)
        integrator.setConstraintTolerance(1e-6)
        context=mm.Context(system,integrator,mm.Platform.getPlatformByName('CUDA'),{'Precision':'double','DeviceIndex':'0'})
        context.setPositions(np.asarray(trajectory[frame])*unit.angstrom)
        initial_energy=context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        mm.LocalEnergyMinimizer.minimize(context,10*unit.kilojoule_per_mole/unit.nanometer,5000)
        relaxed=context.getState(getPositions=True,getEnergy=True,getForces=True)
        coords=np.asarray(relaxed.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
        final_energy=relaxed.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        forces=np.asarray(relaxed.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
        assert np.isfinite(coords).all() and np.isfinite(forces).all() and np.isfinite([initial_energy,final_energy]).all()
        assert final_energy<=initial_energy+1e-3, 'RELAXATION_ENERGY_INCREASE'
        representative=geometry(coords[None,remap,:],spec)
        if 'alkene_EZ_first' in before:
            assert representative['alkene_EZ_first']==before['alkene_EZ_first'], 'RELAXATION_EZ_CHANGED'
        relaxation={'frame_0':frame,'method':'unrestrained minimization in serialized production system',
             'max_iterations':5000,'tolerance_kJ_mol_nm':10,'energy_before_kJ_mol':initial_energy,
             'energy_after_kJ_mol':final_energy,'max_force_kJ_mol_nm':float(np.linalg.norm(forces,axis=1).max()),
             'coordinate_rms_change_A':float(np.sqrt(np.mean(np.sum((coords-trajectory[frame])**2,axis=1)))),
             'before_geometry':before,'after_geometry':representative}
        dump(out/'representative_relaxation.json',relaxation)
        del context,integrator,system

        hold=issues(representative,True)
        dump(out/'representative_qc.json',{'status':'PASS' if not hold else 'HELD','frame_0':frame,
             'method':'nearest aligned CA mean frame after 20 percent discard, then energy minimization',
             'metrics':representative,'hold_reasons':hold})
        assert not hold, ('REPRESENTATIVE_QC_HELD',hold)
        top.coordinates=coords
        candidate=out/'template_candidate.pdb'
        top.save(str(candidate),overwrite=False)
        # Record actual bond semantics alongside coordinates. LINK carries no bond order.
        p1,p2=case['sites'];n1,n2=case['endpoint_atoms']
        a=next(a for a in top.residues[p1-1].atoms if a.name==n1)
        b=next(a for a in top.residues[p2-1].atoms if a.name==n2)
        reloaded=pmd.load_file(str(candidate))
        assert [atomkey(a) for a in reloaded.atoms]==[atomkey(a) for a in top.atoms]
        saved=geometry(np.asarray(reloaded.coordinates)[None,remap,:],spec)
        assert not issues(saved,True), ('SERIALIZED_PDB_QC_HELD',issues(saved,True))
        dump(out/'serialized_pdb_qc.json',saved)
        payload=candidate.read_text()
        pdb_atoms=[line for line in payload.splitlines() if line.startswith(('ATOM  ','HETATM'))]
        link=list(' '*80)
        link[0:6]=list('LINK  ')
        link[12:27]=list(pdb_atoms[a.idx][12:27])
        link[42:57]=list(pdb_atoms[b.idx][12:27])
        link[59:65]=list('  1555');link[66:72]=list('  1555')
        distance=float(np.linalg.norm(reloaded.coordinates[a.idx]-reloaded.coordinates[b.idx]))
        link[73:78]=list(f'{distance:5.2f}')
        remarks=f'REMARK 950 COMPUTED STAPEP TEMPLATE; SEQUENCE-BASED ESMFOLD INITIALIZATION\nREMARK 950 CROSSLINK {p1} {a.residue.name} {n1} {p2} {b.residue.name} {n2} BOND_ORDER {case["bond_order"]}\n'
        candidate.write_text(remarks+''.join(link).rstrip()+'\n'+payload)
        dump(out/'candidate_status.json',{'case_id':case['case_id'],'candidate_pdb_sha256':digest(candidate),
             'final_geometry_passed':True,'trajectory_hold_reasons':trajectory_hold,
             'formal_template_eligible':not trajectory_hold})
        # A geometrically acceptable candidate does not override trajectory holds.
        assert not trajectory_hold, ('TRAJECTORY_QC_HELD_CANDIDATE_SAVED',trajectory_hold,str(candidate))
        target=root/'templates'/(case['case_id']+'.pdb')
        sidecar=target.with_suffix('.json')
        assert not target.exists() and not sidecar.exists(), 'OUTPUT_ALREADY_EXISTS'
        provenance={'case':case,'pdb_sha256':digest(candidate),'run_directory':str(out),
                    'reference_topology_sha256':digest(HERE/'references'/case['case_id']/'pep_vac.prmtop'),
                    'simulation':{'steps':STEPS,'timestep_fs':2,'saved_frames':5000,'temperature_K':300,'solvent':'OBC2','constraints':'HBonds','precision':'double'},
                    'trajectory_geometry':trajectory_metrics,'representative_frame_0':frame,'serialized_geometry':saved,
                    'representative_relaxation':relaxation,'reused_source':state.get('reused_source'),
                    'runner_sha256':digest(__file__),'manifest_sha256':digest(HERE/'manifest.json')}
        dump(out/'template_provenance.json',provenance)
        # Exclusive creation plus atomic replacement of same-directory staging files.
        pending=target.with_suffix('.pdb.pending')
        with pending.open('xb') as f:f.write(candidate.read_bytes())
        dump(sidecar,provenance)
        os.replace(pending,target)
        state.update(status='TEMPLATE_GENERATED_QC_PASS',stage='complete',output=str(target),output_sha256=digest(target),frames=5000)
        dump(out/'run.json',state)
        print('TEMPLATE_GENERATED_QC_PASS',case['case_id'],str(target),flush=True)
    except Exception as exc:
        state.update(status='FAILED_OR_HELD',error=repr(exc),traceback=traceback.format_exc())
        dump(out/'run.json',state)
        raise

def guided_positions(m,top,system,spec,remap,out):
    import numpy as np
    import openmm as mm
    from openmm import unit
    coords=np.asarray(top.coordinates)
    before=m.geometry(coords[None,remap,:],spec)
    guided=mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(system))
    volume='(x1-x4)*((y2-y4)*(z3-z4)-(z2-z4)*(y3-y4))-(y1-y4)*((x2-x4)*(z3-z4)-(z2-z4)*(x3-x4))+(z1-z4)*((x2-x4)*(y3-y4)-(y2-y4)*(x3-x4))'
    force=mm.CustomCompoundBondForce(4,'repair_k*max(0,0.006-s*v)^2;v='+volume)
    force.addGlobalParameter('repair_k',1e6);force.addPerBondParameter('s')
    for c in spec['chirality']:force.addBond([int(remap[i]) for i in c['indices']],[float(c['sign'])])
    guided.addForce(force)
    if spec.get('alkene_torsion'):
        theta=float(m.dihedral(coords[None,remap,:],spec['alkene_torsion'])[0])
        target=3.141592653589793 if spec['expected_alkene_EZ']=='E' else 0.0  # preserve each source case E/Z
        f=mm.CustomTorsionForce('repair_t*(1-cos(theta-target))')
        f.addGlobalParameter('repair_t',1000);f.addPerTorsionParameter('target')
        f.addTorsion(*[int(remap[i]) for i in spec['alkene_torsion']],[target]);guided.addForce(f)
    integrator=mm.VerletIntegrator(1*unit.femtoseconds);integrator.setConstraintTolerance(1e-6)
    ctx=mm.Context(guided,integrator,mm.Platform.getPlatformByName('CUDA'),{'Precision':'double','DeviceIndex':'0'})
    ctx.setPositions(coords*unit.angstrom)
    stages=[]
    schedule=[(1e6,1000),(1e7,1000),(1e8,1000),(1e7,1000),(1e6,100),(1e5,10),(0,0)]
    for k,t in schedule:
        ctx.setParameter('repair_k',k)
        if spec.get('alkene_torsion'):ctx.setParameter('repair_t',t)
        mm.LocalEnergyMinimizer.minimize(ctx,1,10000)
        positions=np.asarray(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom))
        metrics=m.geometry(positions[None,remap,:],spec)
        signed_volumes={c['label']:float(np.linalg.det(positions[[remap[i] for i in c['indices']]][:3]-positions[remap[c['indices'][3]]])*c['sign']*0.001) for c in spec['chirality']}
        stages.append({'k_volume':k,'k_alkene':t,'metrics':metrics,'signed_volumes_nm3':signed_volumes})
        dump(out/'guidance_stages.json',stages)
        (out/('guidance_stage_'+str(len(stages))+'.xml')).write_text(mm.XmlSerializer.serialize(ctx.getState(getPositions=True,getEnergy=True)))
    fixed=np.asarray(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    after=m.geometry(fixed[None,remap,:],spec)
    dump(out/'guided_initialization.json',{'before':before,'after_guidance':after,
       'schedule':schedule,'target_signed_volume_nm3':0.006,
       'expected_alkene_EZ':spec.get('expected_alkene_EZ'),'stereochemistry_source':'Preserved reference topology stereochemical definitions; no reference coordinates',
       'all_repair_forces_removed_before_production':True})
    del ctx,integrator,guided
    assert not after['wrong_chirality'],('GUIDANCE_CHIRALITY_HELD',after)
    if 'alkene_EZ_first' in before:
        assert after['alkene_EZ_first']==spec['expected_alkene_EZ'],'GUIDANCE_REFERENCE_EZ_MISMATCH'
    return fixed*unit.angstrom

def temporal_qc(x,spec,out):
    import numpy as np
    metrics=geometry(x,spec)
    hard=[k for k in issues(metrics) if k not in ['nonbonded_overlap_max_A','alkene_planarity_max_deg']]
    if metrics.get('alkene_EZ_first')!=spec.get('expected_alkene_EZ'):hard.append('expected_source_EZ_configuration')
    overlap=np.zeros(len(x));plane=np.zeros(len(x))
    for start in range(0,len(spec['nonbonded_pairs']),100):
        p=np.asarray(spec['nonbonded_pairs'][start:start+100]);a=p[:,0].astype(int);b=p[:,1].astype(int)
        overlap=np.maximum(overlap,(p[:,2]-np.linalg.norm(x[:,a]-x[:,b],axis=2)).max(axis=1))
    if spec.get('alkene_torsion'):
        tors=dihedral(x,spec['alkene_torsion']);plane=np.minimum(abs(tors),180-abs(tors))
    bad=(overlap>.6)|(plane>30);windows={}
    for name,start in [('all',0),('postburn',1000)]:
        mask=bad[start:];longest=cur=0
        for hit in mask:cur=cur+1 if hit else 0;longest=max(longest,cur)
        windows[name]={'fraction':float(mask.mean()),'longest':longest}
        if mask.mean()>.01 or longest>5:hard.append(name+'_temporal_geometry')
    if overlap.max()>.8 or plane.max()>45:hard.append('gross_geometry_limit')
    result={'policy':'preregistered_temporal_v1_inherited_193_v3','hold_reasons':sorted(set(hard)), 'windows':windows,'overlap_max_A':float(overlap.max()),'planarity_max_deg':float(plane.max())}
    dump(out/'temporal_qc.json',result)
    return result

if __name__=='__main__':
    import fcntl
    root=HERE;manifest=verify_bundle(root);cid=sys.argv[1]
    case=next(c for c in manifest['cases'] if c['case_id']==cid)
    (root/'locks').mkdir(exist_ok=True)
    lock=(root/'locks'/(cid+'.lock')).open('a+')
    fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
    assert not (root/'templates'/(cid+'.pdb')).exists()
    base=root/'runs'/cid;base.mkdir(parents=True,exist_ok=True)
    previous=sorted(base.glob('attempt_*'))
    resume=None
    if previous and (previous[-1]/'run.json').exists():
        last=read(previous[-1]/'run.json')
        if last['status']=='STARTED' and (previous[-1]/'minimized_state.xml').exists():
            assert last['runner_sha256'] in [digest(__file__),'55d5c59baf834fb98cd7f6289d8d4abc73d8af5c7d2d5450c28d9f9926a2d369'] and last['manifest_sha256']==digest(HERE/'manifest.json')
            resume=previous[-1]
    out=resume or base/('attempt_%03d'%(len(previous)+1))
    if not resume:out.mkdir()

    gpu=subprocess.run(['nvidia-smi','--query-gpu=name,uuid,driver_version','--format=csv,noheader'],capture_output=True,text=True,check=True).stdout.strip()
    assert len(gpu.splitlines())==1 and ('RTX 5090' in gpu or 'A800' in gpu),gpu
    dump(out/'gpu.json',{'gpu':gpu,'pod':os.environ.get('HOSTNAME')})
    one(case,root,out,'/workspace/LN_projects/stapep/models/esmfold_v1')
