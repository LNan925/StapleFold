"""Technical input/feature checks and per-case guidance. No predicted-geometry QC."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
def dump(p,x):p.write_text(json.dumps(x,indent=2),encoding='utf-8')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('work');a=ap.parse_args();work=Path(a.work)
    from alphafold3.common import folding_input
    from alphafold3.constants import chemical_components
    from alphafold3.data import featurisation
    from alphafold3.model import feat_batch
    import token_mapping
    path=work/'input.json';raw=json.loads(path.read_text());ref=json.loads((work/'reference.json').read_text());case=ref['case']
    fi=folding_input.Input.from_json(path.read_text(),path);parsed=json.loads(fi.to_json())
    expected=ref['residue_names']
    assert [c.id for c in fi.chains]==[s['protein']['id'] for s in raw['sequences']]
    assert set(c.id for c in fi.chains)==set(expected)
    for c in fi.chains:assert list(c.to_ccd_sequence())==expected[c.id]
    assert raw['modelSeeds']==list(range(1,7)) and raw['bondedAtomPairs']==ref['bondedAtomPairs']
    assert raw['extraCovalentAtomPairs']==[ref['crosslink']]
    assert parsed['extraCovalentAtomPairs']==raw['extraCovalentAtomPairs']
    assert fi.chains[0].to_ccd_sequence()==ref['names']
    assert dict(fi.chains[0].templates[0].query_to_template_map)==dict(zip(range(case['length']),range(case['length'])))
    # Keep frozen raw input; AF3 serialisation can group identical chain IDs.
    (work/'parser_roundtrip.json').write_text(fi.to_json())
    print('PARSER_PASS',flush=True)
    ccd=chemical_components.Ccd(user_ccd=fi.user_ccd)
    batches=featurisation.featurise_input(fold_input=fi,ccd=ccd,buckets=(256,512,768,1024,1280,1536),verbose=True)
    assert len(batches)==6
    xyz={('A',r['resi'],r['name']):np.array(r['xyz'],np.float32) for r in ref['atoms'] if r['element'] not in ['H','D']}
    keys=[('A',e['position'],e['atom']) for e in case['endpoints']];lookup0=None;checks=[];selected_bucket=None
    for seed,batch in zip(fi.rng_seeds,batches):
        rows=token_mapping.make_rows(batch,fi)
        lookup={(r['chain_id'],int(r['residue_index']),r['atom_name']):(int(r['token_row']),int(r['atom_slot'])) for r in rows}
        assert len(lookup)==len(rows)
        # These are atom identity and feature index checks, not geometric selection.
        peptide_lookup={k for k in lookup if k[0]=='A'}
        assert peptide_lookup==set(xyz),{'missing_atoms':sorted(set(xyz)-peptide_lookup),'extra_atoms':sorted(peptide_lookup-set(xyz))}
        assert {k[0] for k in lookup}==set(expected)
        for cid,names in expected.items():
            assert {k[1] for k in lookup if k[0]==cid}==set(range(1,len(names)+1)),('FEATURE_RESIDUE_SET',cid)
            assert all((cid,r,n) in lookup for r in range(1,len(names)+1) for n in ['N','CA','C','O']),('FEATURE_BACKBONE_MISSING',cid)
        if lookup0 is None:lookup0=lookup;token_mapping.write_csv(rows,work/'token_atoms.csv')
        else:assert lookup==lookup0,'seed atom mapping changed'
        fb=feat_batch.Batch.from_data_dict(batch);mask=np.asarray(fb.predicted_structure_info.atom_mask)
        if selected_bucket is None:selected_bucket=int(mask.shape[0])
        assert mask.shape[0]==selected_bucket and all(mask[r,s]>0 for r,s in lookup.values())
        i,j=[lookup[k][0] for k in keys];tf=fb.token_features
        pairmask=np.asarray(tf.extra_cov_token_pair_mask);order=np.asarray(tf.extra_cov_token_bond_order)
        assert {tuple(x) for x in np.argwhere(pairmask>0).tolist()}=={(i,j),(j,i)}
        assert order[i,j]==order[j,i]==case['bond_order']
        checks.append({'seed':int(seed),'endpoint_token_rows':[i,j],'bond_order':int(order[i,j]),'atom_count':len(lookup)})
    roots=[e['position'] for e in case['endpoints']]
    anchors=[('A',r,n) for r in range(min(roots),max(roots)+1) for n in ['N','CA','C']]
    weighted=[k for k in anchors for _ in range(6 if k[1] in roots else 1)]
    targets=[k for k in xyz if k[1] in roots and k[2] not in ['N','CA','C','O','OXT']]
    def idx(ks,col):return np.array([lookup0[k][col] for k in ks],np.int32)
    payload={'v9_version':np.asarray('V9.3B_root_weighted_r6_'+case['id']),
       'anchor_rows':idx(weighted,0),'anchor_slots':idx(weighted,1),'template_anchor_pos':np.array([xyz[k] for k in weighted],np.float32),
       'target_rows':idx(targets,0),'target_slots':idx(targets,1),'template_target_pos':np.array([xyz[k] for k in targets],np.float32),
       'target_weights':np.array([2.0 if k in keys else 1.0 for k in targets],np.float32),
       'target_group':np.array([0 if k[1]==roots[0] else 1 for k in targets],np.int32),
       'num_tokens':np.array(selected_bucket,np.int32),'root_residues':np.array(roots,np.int32),'root_repeat':np.array(6,np.int32),'middle_repeat':np.array(1,np.int32)}
    npz=work/'guidance.npz';np.savez_compressed(npz,**payload)
    with np.load(npz,allow_pickle=False) as z:assert all(np.array_equal(z[k],v) for k,v in payload.items())
    dump(work/'feature_summary.json',{'status':'FEATURE_INPUT_PASS','seeds':checks,'npz_sha256':hashlib.sha256(npz.read_bytes()).hexdigest(),
         'anchor_count':len(weighted),'target_count':len(targets),'selected_bucket':selected_bucket,'chain_count':len(fi.chains),'guidance_chain':'A','predicted_geometry_screening':False})
    print('FEATURE_INPUT_PASS',flush=True)
if __name__=='__main__':main()
