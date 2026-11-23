"""Build a complete complex input and validate both seeds before GPU dispatch."""
import importlib.util,sys,shutil,traceback
from common import *
def build(cid):
 item=read(ROOT/'source_cases'/(cid+'.json'));c=item['case'];parent=read(ROOT/'parents'/(item['parent_key']+'.json'))
 assert sha(item['template_pdb'])==item['source_pdb_sha256'] and sha(item['template_metadata'])==item['metadata_sha256']
 assert sha(SOURCE/item['source']['native_input'])==parent['native_sha256']
 assert parent['protein_residue_count']+c['length']<=4000,'OVERSIZE_COMPLEX_REQUIRES_LARGER_RUNTIME'
 msas={};searches={}
 for p in parent['proteins']:
  qid=p['query_id'];d=ROOT/'msa_cache'/qid;md=read(d/'READY.json')
  assert searched_msa_valid(md) and md['query']==p['query']
  assert sha(d/'unpaired.a3m')==md['msa_sha256'];msas[p['id']]=(d/'unpaired.a3m').read_text();searches[p['id']]=md
 mono=ROOT/'mono';src=mono/'source/batch0';src.mkdir(parents=True,exist_ok=True)
 for suffix,original in [('.pdb',item['template_pdb']),('.json',item['template_metadata'])]:
  dest=src/(cid+suffix)
  if not dest.exists():dest.symlink_to(original)
  assert dest.resolve()==Path(original).resolve()
 assert read(mono/'campaign_manifest.json')['source_batches'][0]['manifest_sha256']==read(item['template_metadata'])['manifest_sha256']
 unfinished=mono/'cases_work_v2'/cid
 if unfinished.exists():
  history=mono/'preparation_history';history.mkdir(exist_ok=True);unfinished.rename(history/(cid+'_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S')))
 spec=importlib.util.spec_from_file_location('mono_builder',ROOT/'mono_builder.py');builder=importlib.util.module_from_spec(spec)
 text=(ROOT/'mono_builder.py').read_text().replace('ROOT = Path(__file__).resolve().parent',"ROOT = Path(__file__).resolve().parent / 'mono'")
 exec(compile(text,str(ROOT/'mono_builder.py'),'exec'),builder.__dict__)
 builder.build({'batch':0,'case_id':cid,'case':c,'source_pdb_sha256':item['source_pdb_sha256']})
 old=mono/'cases_v2'/cid;raw=read(old/'input.json');ref=read(old/'reference.json');peptide=raw['sequences'][0]['protein'];peptide['id']='B'
 receptor=[]
 for p in parent['proteins']:
  receptor.append({'protein':{'id':p['id'],'sequence':p['sequence'],'modifications':p['modifications'],'unpairedMsa':msas[p['id']],'pairedMsa':'','templates':[]}})
 raw['sequences']=[receptor[0],{'protein':peptide}]+receptor[1:]+parent['ligands'];raw['name']=cid+'_modified_complex_2seeds'
 for pair in raw['bondedAtomPairs']:
  for a in pair:assert a[0]=='A';a[0]='B'
 for pair in raw['extraCovalentAtomPairs']:pair['chainId1']=pair['chainId2']='B'
 source_bonds=raw['bondedAtomPairs']+parent['bonds']
 raw['bondedAtomPairs']=unique_bonds(source_bonds);raw['userCCD']+='\n'+parent['environment_ccd']
 ref['residue_names']={'A':parent['expected_proteins']['A'],'B':ref['names'],**{k:v for k,v in parent['expected_proteins'].items() if k!='A'}}
 ref['ligand_names']=parent['ligand_names'];ref['bondedAtomPairs']=raw['bondedAtomPairs'];ref['crosslink']=raw['extraCovalentAtomPairs'][0]
 work=ROOT/'cases'/cid;work.mkdir(parents=True,exist_ok=True)
 assert not (work/'READY.json').exists() and not (ROOT/'done'/(cid+'.json')).exists(),'REFUSE_PREPARED_OR_COMPLETED_OVERWRITE'
 dump(work/'bond_normalisation.json',{'source_bond_entries':source_bonds,'unique_bond_entries':raw['bondedAtomPairs'],'duplicate_entries_removed':len(source_bonds)-len(raw['bondedAtomPairs']),'policy':'identical unordered atom pairs collapse to one bond; distinct chemistry retained'})
 dump(work/'msa_search_summary.json',{'policy':'real exact-query searches required; genuine zero-homolog results retained without fabricated rows','chains':{ch:{'query_id':md['query_id'],'rows':md['rows'],'status':md['status'],'archive_sha256':md['archive_sha256']} for ch,md in searches.items()}})
 for name,obj in [('input.json',raw),('reference.json',ref)]:dump(work/name,obj)
 (work/'template.cif').write_bytes((old/'template.cif').read_bytes());(work/'userCCD.cif').write_text(raw['userCCD'])
 dump(work/'provenance.json',{'source':item,'native_sha256':parent['native_sha256'],'receptor_MSA_searches':searches,'receptor_chains':[p['id'] for p in parent['proteins']],'guidance_chain':'B','ligand_chains':parent['ligand_names'],'source_ccd_hashes':parent['ccd_hashes'],'source_atom_mapping':parent['source_atom_mapping'],'source_connections':parent['source_connections'],'sequence_policy':parent['sequence_policy'],'peptide_template_policy':'independent sequence-built StaPep; original complex peptide coordinates unused','input_sha256':sha(work/'input.json')})
 sys.path.insert(0,str(ROOT));sys.path.insert(1,'/workspace/pilot_batch1011_20261027/helper')
 import features_complex
 sys.argv=['features_complex.py',str(work)];features_complex.main();fs=read(work/'feature_summary.json')
 assert fs['guidance_chain']=='B' and fs['chain_count']==len(raw['sequences'])
 dump(work/'READY.json',{'status':'COMPLEX_FEATURES_PASS','case_id':cid,'input_sha256':sha(work/'input.json'),'guidance_sha256':sha(work/'guidance.npz'),'feature_summary_sha256':sha(work/'feature_summary.json'),'bucket':fs['selected_bucket'],'receptor_chain_count':len(receptor),'ligand_chain_count':len(parent['ligands']),'utc':now()})
if __name__=='__main__':build(sys.argv[1])
