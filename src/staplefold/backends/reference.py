"""Independent sequence-built reference topology and explicit stereochemical contract."""
import collections,hashlib,json,os,subprocess
from pathlib import Path
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False))
def leap_path(path):
 value=str(path)
 assert not any(c in value for c in ['\n','\r','"']), 'UNSUPPORTED_LEAP_PATH_CHARACTER'
 return '"'+value+'"'

def ensure_reference(case, directory, parameters, amberhome):
 import numpy as np
 import parmed as pmd
 from stapep.params import reversed_amino_acid_dict
 d=Path(directory);parameters=Path(parameters);d.mkdir(parents=True,exist_ok=True)
 if (d/'reference_receipt.json').exists():
  r=json.loads((d/'reference_receipt.json').read_text())
  assert r['case_sha256']==hashlib.sha256(json.dumps(case,sort_keys=True).encode()).hexdigest()
  for n,h in r['files'].items():assert sha(d/n)==h
  return
 names=[reversed_amino_acid_dict.get(t,t) for t in case['tokens']]
 names=['HIE' if n=='HIS' else n for n in names]
 for pair in case['source_disulfides']:
  for pos in pair:
   assert names[pos-1]=='CYS';names[pos-1]='CYX'
 assert names[0] not in ['PR3','PR5','PR8','PS3','PS5','PS8','ORA','ORB']
 assert names[-1] not in ['PR3','PR5','PR8','PS3','PS5','PS8','ORA','ORB']
 seqnames=names.copy();seqnames[0]='N'+seqnames[0];seqnames[-1]='C'+seqnames[-1]
 script=['source leaprc.protein.ff14SB','set default PBRadii mbondi3']
 for n in sorted(set(names)&{'PR3','PR5','PR8','PS3','PS5','PS8','ORA','ORB'}):
  bn=n if n in ['ORA','ORB'] else n.lower()
  script+=['loadAmberPrep '+leap_path(parameters/(bn+'.prepin')),'loadAmberParams '+leap_path(parameters/('frcmod.'+bn))]
 if case['group']=='G0':script+=['loadAmberParams '+leap_path(parameters/'frcmod.ORA_ORB')]
 script+=['pep = sequence { '+' '.join(seqnames)+' }']
 for i,j in case['source_disulfides']:script+=['bond pep.%d.SG pep.%d.SG S'%(i,j)]
 i,j=case['sites'];a,b=case['endpoint_atoms']
 script+=['bond pep.%d.%s pep.%d.%s %s'%(i,a,j,b,'D' if case['bond_order']==2 else 'S'),'saveAmberParm pep pep_vac.prmtop pep_vac.inpcrd','quit']
 (d/'reference.leap').write_text('\n'.join(script)+'\n')
 with (d/'tleap.log').open('w') as f:subprocess.run([str(Path(amberhome)/'bin/tleap'),'-f','reference.leap'],cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True)
 assert 'Errors = 0' in (d/'tleap.log').read_text(), 'REFERENCE_TLEAP_ERROR'
 top=pmd.load_file(str(d/'pep_vac.prmtop'),xyz=str(d/'pep_vac.inpcrd'))
 assert [r.name for r in top.residues]==names,([r.name for r in top.residues],names)
 lookup={(a.residue.idx+1,a.name):a for a in top.atoms};ends=[lookup[(p,n)] for p,n in zip(case['sites'],case['endpoint_atoms'])]
 expectedcross={frozenset(a.idx for a in ends)}|{frozenset([lookup[(i,'SG')].idx,lookup[(j,'SG')].idx]) for i,j in case['source_disulfides']}
 actualcross=set()
 for bond in top.bonds:
  assert bond.type is not None and bond.type.k>0 and bond.type.req>0
  x,y=bond.atom1,bond.atom2
  if x.residue.idx!=y.residue.idx and not (abs(x.residue.idx-y.residue.idx)==1 and {x.name,y.name}=={'C','N'}):actualcross.add(frozenset([x.idx,y.idx]))
 assert actualcross==expectedcross,'UNEXPECTED_COVALENT_GRAPH'
 for k in range(1,len(names)):assert lookup[(k,'C')] in lookup[(k+1,'N')].bond_partners
 assert (len(names),'OXT') in lookup
 for term in top.angles:assert term.type is not None and term.type.k>0
 for term in top.dihedrals:assert term.type is not None
 charge=sum(a.charge for a in top.atoms);assert abs(charge-round(charge))<.01, ('NONINTEGER_NET_CHARGE',charge)
 if 'expected_peptide_charge' in case:assert abs(charge-case['expected_peptide_charge'])<.01,(charge,case['expected_peptide_charge'])
 cross=next(b for b in top.bonds if frozenset([b.atom1.idx,b.atom2.idx])==frozenset(a.idx for a in ends))
 if case['bond_order']==2:
  assert 1.28<cross.type.req<1.41 and all(a.type=='CM' for a in ends)
  for a in ends:assert len(a.bond_partners)==3 and sum(b.atomic_number==1 for b in a.bond_partners)==1
  # Post-metathesis half-bridge carbon counts, rather than precursor SMILES atom counts.
  carbon_counts={'PR3':5,'PS3':5,'PR5':7,'PS5':7,'PR8':10,'PS8':10}
  for pos in case['sites']:
   r=top.residues[pos-1];assert sum(a.atomic_number==6 for a in r.atoms)==carbon_counts[r.name]
 else:
  for a in ends:assert len(a.bond_partners)==4 and sum(b.atomic_number==1 for b in a.bond_partners)==2
  assert any(a.atomic_number==8 for a in ends[0].bond_partners) and any(a.atomic_number==7 for a in ends[1].bond_partners)
 modified=set(names)&{'PR3','PR5','PR8','PS3','PS5','PS8','ORA','ORB'}
 spec={'heavy_bonds':[[b.atom1.idx,b.atom2.idx,float(b.type.req)] for b in top.bonds if b.atom1.atomic_number>1 and b.atom2.atomic_number>1],
 'local_angles':[{'indices':[a.atom1.idx,a.atom2.idx,a.atom3.idx],'theteq':float(a.type.theteq)} for a in top.angles if all(x.atomic_number>1 for x in [a.atom1,a.atom2,a.atom3]) and any(x.residue.name in modified for x in [a.atom1,a.atom2,a.atom3])],
 'chirality':[],'endpoint_indices':[a.idx for a in ends],'guanidine_planes':[],'nonbonded_pairs':[],'expected_alkene_EZ':case['declared_EZ']}
 stereocheck=[]
 for res in top.residues:
  by={a.name:a for a in res.atoms}
  if res.name!='GLY':
   ca=by['CA'];other=[a for a in ca.bond_partners if a.name not in ['N','C']];assert len(other)==2
   other.sort(key=lambda a:(a.atomic_number,sum(b.atomic_number>1 for b in a.bond_partners)),reverse=True)
   ids=[by['N'].idx,by['C'].idx,other[0].idx,other[1].idx];sign=-1 if res.name in ['PR3','PR5','PR8','ORA','ORB'] else 1
   spec['chirality'].append({'label':str(res.idx+1)+'_CA','indices':ids,'sign':sign})
   xyz=top.coordinates[ids];vol=float(np.linalg.det(xyz[:3]-xyz[3]))
   assert vol*sign>0,('REFERENCE_RESIDUE_STEREOCHEMISTRY',res.name,vol,sign)
   stereocheck.append({'position':res.idx+1,'residue':res.name,'signed_volume_A3':vol,'expected_orientation_sign':sign})
  for name,ids,sign in [('THR',['OG1','CA','CG2','HB'],-1),('ILE',['CA','CG1','CG2','HB'],1)]:
   if res.name==name:spec['chirality'].append({'label':str(res.idx+1)+'_CB','indices':[by[n].idx for n in ids],'sign':sign})
  plane={'ORA':['C1','N1','N2','N4'],'ORB':['C1','N1','N2','N3']}.get(res.name)
  if plane:spec['guanidine_planes'].append([by[n].idx for n in plane])
 if case['bond_order']==2:spec['alkene_torsion']=[lookup[(case['sites'][0],'C3')].idx,ends[0].idx,ends[1].idx,lookup[(case['sites'][1],'C3')].idx]
 heavy=[a for a in top.atoms if a.atomic_number>1];radius={6:1.7,7:1.55,8:1.52,16:1.8}
 for idx,a in enumerate(heavy):
  seen={a.idx};front={a.idx}
  for _ in range(3):front={b.idx for k in front for b in top.atoms[k].bond_partners}-seen;seen|=front
  for b in heavy[idx+1:]:
   if b.idx not in seen:spec['nonbonded_pairs'].append([a.idx,b.idx,radius[a.atomic_number]+radius[b.atomic_number]])
 dump(d/'geometry_spec.json',spec);dump(d/'identity.json',{'residue_names':names,'disulfides':case['source_disulfides'],'charge':charge})
 dump(d/'topology_audit.json',{'status':'CHEMICAL_GRAPH_AND_TEMPLATE_CHIRALITY_PASS','net_charge':charge,'crosslink_req_A':cross.type.req,'stereochemistry':stereocheck,'bond_order':case['bond_order'],'expected_EZ':case['declared_EZ'],'geometry_reference_coordinates_used_for_generation':False})
 dump(d/'reference_receipt.json',{'case_sha256':hashlib.sha256(json.dumps(case,sort_keys=True).encode()).hexdigest(),'files':{n:sha(d/n) for n in ['pep_vac.prmtop','geometry_spec.json','identity.json','topology_audit.json','reference.leap']}})
