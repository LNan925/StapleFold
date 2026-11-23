"""Build peptide-template + receptor-search inputs, retaining all source chains."""
import argparse,collections,hashlib,json,math,re
from pathlib import Path
HERE=Path(__file__).resolve().parent
AA=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
CUSTOM={'PR8','PS5','HIE','ORA','ORB'}
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def quote(x):
    x=str(x)
    return x if re.fullmatch(r'[A-Za-z0-9_.:+?-]+',x) else "'"+x+"'"
def loop(prefix,fields,rows):return 'loop_\n'+'\n'.join(prefix+f for f in fields)+'\n'+'\n'.join(' '.join(quote(v) for v in r) for r in rows)+'\n#\n'
def sequence(names):return ''.join(AA.get(n,'H' if n=='HIE' else 'X') for n in names)
def query(names):return ''.join(AA.get(n,'X') for n in names)
def modifications(names):return [{'ptmType':n,'ptmPosition':i} for i,n in enumerate(names,1) if n in CUSTOM]
def ccd_subset(names):
    text=(HERE/'master_userCCD.cif').read_text();blocks={}
    for match in re.finditer(r'(?ms)^data_(\w+)\s*\n.*?(?=^data_|\Z)',text):blocks[match[1]]=match[0]
    selected=sorted(set(names)&CUSTOM)
    assert set(selected)<=set(blocks),('CCD_BLOCK_MISSING',selected)
    return '\n'.join(blocks[n] for n in selected)
def prepare(case,source,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);atoms=[];seen=set();names={};chains=set()
    for line in Path(source).read_text().splitlines():
        if not line.startswith(('ATOM  ','HETATM')):continue
        assert line[16:17] in [' ','A'] and not line[26:27].strip(),'TEMPLATE_ALTLOC_OR_INSERTION'
        r=int(line[22:26]);n=line[12:16].strip();rn=line[17:20].strip();chains.add(line[21])
        assert (r,n) not in seen,'DUPLICATE_TEMPLATE_ATOM';seen.add((r,n));names[r]=rn
        atoms.append({'resi':r,'resname':rn,'name':n,'element':line[76:78].strip(),
                      'xyz':[float(line[a:b]) for a,b in [(30,38),(38,46),(46,54)]]})
    assert len(chains)==1 and sorted(names)==list(range(1,case['length']+1))
    assert [names[r] for r in sorted(names)]==case['pdb_residue_names'],'TEMPLATE_SEQUENCE_MISMATCH'
    assert all(a['element'] for a in atoms),'TEMPLATE_ELEMENT_MISSING'
    seq=sequence(case['pdb_residue_names']);msa=query(case['pdb_residue_names'])
    allnames=case['pdb_residue_names']+[n for r in case['receivers'] for n in r['residue_names']]
    ccd=ccd_subset(allnames);(out/'userCCD.cif').write_text(ccd)
    text='data_'+case['id']+'\n_entry.id '+case['id']+'\n_pdbx_audit_revision_history.revision_date 2026-10-15\n#\n'
    text+=loop('_entity.',['id','type'],[['1','polymer']])
    text+=loop('_entity_poly.',['entity_id','type','pdbx_seq_one_letter_code','pdbx_seq_one_letter_code_can','pdbx_strand_id'],[['1','polypeptide(L)',seq,seq,'A']])
    text+=loop('_struct_asym.',['id','entity_id'],[['A','1']])
    text+=loop('_entity_poly_seq.',['entity_id','num','mon_id','hetero'],[['1',r,names[r],'n'] for r in sorted(names)])
    text+=loop('_pdbx_poly_seq_scheme.',['asym_id','entity_id','seq_id','mon_id','pdb_seq_num','auth_seq_num','pdb_mon_id','auth_mon_id','pdb_strand_id','hetero'],[['A','1',r,names[r],r,r,names[r],names[r],'A','n'] for r in sorted(names)])
    text+=loop('_chem_comp.',['id','type','mon_nstd_parent_comp_id'],[[n,'D-peptide linking' if n in ['PR8','ORA','ORB'] else 'L-peptide linking','HIS' if n=='HIE' else 'ARG' if n in ['ORA','ORB'] else 'ALA' if n in CUSTOM else '?'] for n in sorted(set(names.values()))])
    fields=['group_PDB','id','type_symbol','label_atom_id','label_alt_id','label_comp_id','label_asym_id','label_entity_id','label_seq_id','pdbx_PDB_ins_code','Cartn_x','Cartn_y','Cartn_z','occupancy','B_iso_or_equiv','auth_seq_id','auth_comp_id','auth_asym_id','auth_atom_id','pdbx_PDB_model_num']
    heavy=[a for a in atoms if a['element'] not in ['H','D']]
    text+=loop('_atom_site.',fields,[['ATOM',i,a['element'],a['name'],'.',a['resname'],'A','1',a['resi'],'?']+[f'{v:.3f}' for v in a['xyz']]+['1.00','0.00',a['resi'],a['resname'],'A',a['name'],'1'] for i,a in enumerate(heavy,1)])
    e1,e2=case['endpoints'];lookup={(a['resi'],a['name']):a['xyz'] for a in atoms}
    a,b=[lookup[(e['position'],e['atom'])] for e in [e1,e2]];dist=math.sqrt(sum((x-y)**2 for x,y in zip(a,b)))
    text+=loop('_struct_conn.',['id','conn_type_id','ptnr1_label_asym_id','ptnr1_label_comp_id','ptnr1_label_seq_id','ptnr1_label_atom_id','ptnr2_label_asym_id','ptnr2_label_comp_id','ptnr2_label_seq_id','ptnr2_label_atom_id','pdbx_value_order'],[['crosslink1','covale','A',e1['residue'],e1['position'],e1['atom'],'A',e2['residue'],e2['position'],e2['atom'],'DOUB' if case['bond_order']==2 else 'SING']])
    (out/'template.cif').write_text(text)
    pair={'chainId1':'A','residueIndex1':e1['position'],'atomName1':e1['atom'],'chainId2':'A','residueIndex2':e2['position'],'atomName2':e2['atom'],'targetDistance':round(dist,6),'bondType':'ALKENE_'+case['EZ'] if case['bond_order']==2 else 'COVALENT_SINGLE','bondOrder':case['bond_order']}
    proteins=[{'protein':{'id':'A','sequence':seq,'modifications':modifications(case['pdb_residue_names']),'unpairedMsa':'>query\n'+msa+'\n','pairedMsa':'','templates':[{'mmcif':text,'queryIndices':list(range(case['length'])),'templateIndices':list(range(case['length']))}]}}]
    for r in case['receivers']:
        proteins.append({'protein':{'id':r['id'],'sequence':r['sequence'],'modifications':modifications(r['residue_names'])}})
    data={'name':case['id']+'_complex_bondorder_6seeds','modelSeeds':list(range(1,7)),'sequences':proteins,'userCCD':ccd,'bondedAtomPairs':None,'extraCovalentAtomPairs':[pair],'dialect':'alphafold3','version':3}
    dump(out/'input.json',data);dump(out/'reference.json',{'atoms':atoms,'names':case['pdb_residue_names'],'case':case})
    return data

def chain_names(case):return {'A':case['pdb_residue_names'],**{r['id']:r['residue_names'] for r in case['receivers']}}
def validate(fi,case,raw,processed=False):
    parsed=json.loads(fi.to_json());assert parsed['modelSeeds']==list(range(1,7))
    assert parsed['extraCovalentAtomPairs']==raw['extraCovalentAtomPairs'],'COVALENT_RECORD_CHANGED'
    expected=chain_names(case);assert [c.id for c in fi.chains]==list(expected),'CHAIN_ID_ORDER_CHANGED'
    for chain in fi.chains:
        assert list(chain.to_ccd_sequence())==expected[chain.id],('CCD_SEQUENCE_CHANGED',chain.id)
    assert dict(fi.chains[0].templates[0].query_to_template_map)==dict(zip(range(case['length']),range(case['length'])))
    if not processed:
        for c in fi.chains[1:]:assert c.unpaired_msa is None and c.paired_msa is None and c.templates is None,'RECEPTOR_SEARCH_DISABLED'
    return parsed

def normalise_first_query(msa,names):
    if not msa:return '',False
    lines=msa.splitlines();assert lines and lines[0].startswith('>'),'MSA_HEADER_MISSING'
    end=next((i for i in range(1,len(lines)) if lines[i].startswith('>')),len(lines))
    old=''.join(x.strip() for x in lines[1:end]);new=query(names)
    assert old in [sequence(names),new],('MSA_FIRST_QUERY_MISMATCH',old,new)
    return '\n'.join([lines[0],new]+lines[end:])+'\n',old!=new

def process_data(source,initial,case,dest):
    from alphafold3.common import folding_input
    fi=folding_input.Input.from_json(Path(source).read_text(),Path(source));raw=json.loads(Path(initial).read_text())
    parsed=validate(fi,case,raw,True);names=chain_names(case);changes=[]
    assert parsed['sequences'][0]['protein']['templates']==raw['sequences'][0]['protein']['templates'],'PEPTIDE_TEMPLATE_CHANGED'
    for item in parsed['sequences']:
        p=item['protein'];cid=p['id'];assert isinstance(cid,str)
        assert p.get('unpairedMsa'),'PROCESSED_UNPAIRED_MSA_MISSING '+cid
        for field in ['unpairedMsa','pairedMsa']:
            text,changed=normalise_first_query(p.get(field,''),names[cid]);p[field]=text
            if changed:changes.append({'chain':cid,'field':field,'change':'first query only; custom HIE encoded as X'})
        if cid!='A':assert isinstance(p.get('templates'),list),'RECEPTOR_TEMPLATES_NOT_PROCESSED'
    dump(dest,parsed)
    check=folding_input.Input.from_json(Path(dest).read_text(),Path(dest));validate(check,case,raw,True)
    return changes

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('case');ap.add_argument('template');ap.add_argument('out');a=ap.parse_args()
    prepare(json.loads(Path(a.case).read_text()),Path(a.template),Path(a.out))
