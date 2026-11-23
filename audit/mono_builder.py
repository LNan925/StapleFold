"""Prepare one immutable AF3 v4 input per PASS source template."""
import hashlib
import json
import math
import re
import shutil
import traceback
from collections import Counter
from pathlib import Path

from prior_template_builder import loop

ROOT = Path(__file__).resolve().parent
M = json.loads((ROOT / 'campaign_manifest.json').read_text(encoding='utf-8'))
PILOT = set(M['pilot_completed_ids'])
ONE = dict(zip('ACDEFGHIKLMNPQRSTVWY',
               'ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split()))
BACK = {v: k for k, v in ONE.items()}
SPECIAL = {'CYX', 'HIE', 'PR3', 'PR5', 'PS3', 'PR8', 'PS8', 'PS5', 'ORA', 'ORB'}
blocks = {m.group(1): m.group(0) for m in re.finditer(
    r'(?ms)^data_(\w+)\s*\n.*?(?=^data_|\Z)',
    (ROOT / 'custom_components.cif').read_text(encoding='utf-8'))}
assert set(blocks) == SPECIAL

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n',
                    encoding='utf-8')

def expected_residue_names(case):
    disulfide_positions = {p for pair in case['source_disulfides'] for p in pair}
    modified = {'R3': 'PR3', 'R5': 'PR5', 'S3': 'PS3',
                'R8': 'PR8', 'S8': 'PS8', 'S5': 'PS5', 'ORA': 'ORA', 'ORB': 'ORB'}
    result = []
    for pos, token in enumerate(case['tokens'], 1):
        if token in modified:
            result.append(modified[token])
        elif token == 'H':
            result.append('HIE')
        elif token == 'C' and pos in disulfide_positions:
            result.append('CYX')
        else:
            result.append(ONE[token])
    return result

def build(item):
    batch, cid, case = item['batch'], item['case_id'], item['case']
    source = ROOT / 'source' / f'batch{batch}'
    pdb, meta = source / f'{cid}.pdb', source / f'{cid}.json'
    assert sha(pdb) == item['source_pdb_sha256']
    md = json.loads(meta.read_text(encoding='utf-8'))
    assert md['case'] == case and md['pdb_sha256'] == sha(pdb)
    names_expected = expected_residue_names(case)
    assert len(names_expected) == case['length']
    names, atoms, seen, chains = {}, [], set(), set()
    for line in pdb.read_text(encoding='utf-8').splitlines():
        if not line.startswith(('ATOM  ', 'HETATM')):
            continue
        assert line[16:17] in (' ', 'A') and not line[26:27].strip(), 'ALTLOC_OR_INSERTION'
        r = int(line[22:26]); atom = line[12:16].strip()
        res = line[17:20].strip(); elem = line[76:78].strip().upper()
        assert (r, atom) not in seen, ('DUPLICATE_ATOM', cid, r, atom)
        seen.add((r, atom)); names[r] = res; chains.add(line[21])
        assert elem
        if elem in ('H', 'D'):
            continue
        atoms.append({'resi': r, 'resname': res, 'name': atom,
                      'element': elem, 'xyz': [float(line[i:i+8]) for i in (30, 38, 46)]})
    assert len(chains) == 1 and sorted(names) == list(range(1, case['length'] + 1))
    residue_names = [names[r] for r in sorted(names)]
    assert residue_names == names_expected, ('RESIDUE_IDENTITY', cid, residue_names, names_expected)
    assert len({(a['resi'], a['name']) for a in atoms}) == len(atoms)
    custom = sorted(set(residue_names) & SPECIAL)
    assert set(custom) <= set(blocks), ('CUSTOM_CCD_MISSING', cid, custom, sorted(blocks))
    user_ccd = '\n'.join(blocks[n].rstrip() for n in custom) + '\n'

    seq = ''.join('H' if n == 'HIE' else BACK.get(n, 'X') for n in residue_names)
    msa = ''.join('A' if n == 'PR5' else 'C' if n == 'PR3' else BACK.get(n, 'X') if n not in SPECIAL else 'X'
                  for n in residue_names)
    modifications = [{'ptmType': n, 'ptmPosition': i}
                     for i, n in enumerate(residue_names, 1) if n in SPECIAL]
    p1, p2 = case['sites']; a1, a2 = case['endpoint_atoms']
    xyz = {(a['resi'], a['name']): a['xyz'] for a in atoms}
    dist = round(math.dist(xyz[p1, a1], xyz[p2, a2]), 6)
    assert math.isfinite(dist) and 1.0 < dist < 2.5, ('CROSSLINK_DISTANCE', cid, dist)
    order = case['bond_order']
    assert order in (1, 2)
    cross = {'chainId1': 'A', 'residueIndex1': p1, 'atomName1': a1,
             'chainId2': 'A', 'residueIndex2': p2, 'atomName2': a2,
             'targetDistance': dist,
             'bondType': 'ALKENE_' + case['declared_EZ'] if order == 2 else 'COVALENT_SINGLE',
             'bondOrder': order}
    bonds = [[['A', p1, a1], ['A', p2, a2]]] + [
        [['A', i, 'SG'], ['A', j, 'SG']] for i, j in case['source_disulfides']]

    text = ('data_' + cid + '\n_entry.id ' + cid +
            '\n_pdbx_audit_revision_history.revision_date 2026-10-15\n#\n')
    text += loop('_entity.', ['id', 'type'], [['1', 'polymer']])
    text += loop('_entity_poly.', ['entity_id', 'type', 'pdbx_seq_one_letter_code',
                                   'pdbx_seq_one_letter_code_can', 'pdbx_strand_id'],
                 [['1', 'polypeptide(L)', seq, seq, 'A']])
    text += loop('_struct_asym.', ['id', 'entity_id'], [['A', '1']])
    text += loop('_entity_poly_seq.', ['entity_id', 'num', 'mon_id', 'hetero'],
                 [['1', r, names[r], 'n'] for r in sorted(names)])
    text += loop('_pdbx_poly_seq_scheme.', ['asym_id', 'entity_id', 'seq_id', 'mon_id',
                                           'pdb_seq_num', 'auth_seq_num', 'pdb_mon_id',
                                           'auth_mon_id', 'pdb_strand_id', 'hetero'],
                 [['A', '1', r, names[r], r, r, names[r], names[r], 'A', 'n']
                  for r in sorted(names)])
    text += loop('_chem_comp.', ['id', 'type', 'mon_nstd_parent_comp_id'],
                 [[n, 'D-peptide linking' if n in ('PR3', 'PR5', 'PR8', 'ORA', 'ORB')
                   else 'L-peptide linking',
                   'CYS' if n == 'CYX' else 'HIS' if n == 'HIE' else
                   'ARG' if n in ('ORA', 'ORB') else 'ALA' if n in SPECIAL else '?']
                  for n in sorted(set(names.values()))])
    fields = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id',
              'label_comp_id', 'label_asym_id', 'label_entity_id', 'label_seq_id',
              'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy',
              'B_iso_or_equiv', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id',
              'auth_atom_id', 'pdbx_PDB_model_num']
    text += loop('_atom_site.', fields, [
        ['ATOM', i, a['element'], a['name'], '.', a['resname'], 'A', '1', a['resi'], '?']
        + [f'{v:.3f}' for v in a['xyz']]
        + ['1.00', '0.00', a['resi'], a['resname'], 'A', a['name'], '1']
        for i, a in enumerate(atoms, 1)])
    conn_fields = ['id', 'conn_type_id', 'ptnr1_label_asym_id', 'ptnr1_label_comp_id',
                   'ptnr1_label_seq_id', 'ptnr1_label_atom_id', 'ptnr2_label_asym_id',
                   'ptnr2_label_comp_id', 'ptnr2_label_seq_id', 'ptnr2_label_atom_id',
                   'pdbx_value_order']
    conns = [['crosslink1', 'covale', 'A', names[p1], p1, a1,
              'A', names[p2], p2, a2, 'DOUB' if order == 2 else 'SING']]
    conns += [[f'disulfide{k}', 'disulf', 'A', names[i], i, 'SG',
               'A', names[j], j, 'SG', 'SING']
              for k, (i, j) in enumerate(case['source_disulfides'], 1)]
    text += loop('_struct_conn.', conn_fields, conns)
    input_data = {'name': cid + f'_r2_batch{batch}_stapledfold_full_2seeds',
                  'modelSeeds': [1, 2],
                  'sequences': [{'protein': {'id': 'A', 'sequence': seq,
                    'modifications': modifications, 'unpairedMsa': '>query\n' + msa + '\n',
                    'pairedMsa': '', 'templates': [{'mmcif': text,
                    'queryIndices': list(range(case['length'])),
                    'templateIndices': list(range(case['length']))}]}}],
                  'userCCD': user_ccd, 'bondedAtomPairs': bonds,
                  'extraCovalentAtomPairs': [cross], 'dialect': 'alphafold3',
                  'version': 4}
    ref = {'case': {'id': cid, 'length': case['length'], 'bond_order': order,
                    'endpoints': [{'position': p1, 'atom': a1},
                                  {'position': p2, 'atom': a2}]},
           'names': residue_names, 'residue_names': {'A': residue_names},
           'bondedAtomPairs': bonds, 'crosslink': cross, 'atoms': atoms}
    target = ROOT / 'cases_v2' / cid
    target.parent.mkdir(exist_ok=True)
    if target.exists():
        ready = target / 'INPUT_READY.json'
        assert ready.exists(), ('PARTIAL_INPUT_EXISTS', cid)
        result = json.loads(ready.read_text(encoding='utf-8'))
        for name, expected in result['files'].items():
            assert sha(target / name) == expected, ('INPUT_DRIFT', cid, name)
        return result
    temp = ROOT / 'cases_work_v2' / cid
    temp.parent.mkdir(exist_ok=True)
    assert not temp.exists(), ('PARTIAL_WORK_EXISTS', cid)
    temp.mkdir(parents=True)
    dump(temp / 'input.json', input_data)
    dump(temp / 'reference.json', ref)
    (temp / 'template.cif').write_text(text, encoding='utf-8')
    (temp / 'userCCD.cif').write_text(user_ccd, encoding='utf-8')
    prov = {'batch': batch, 'case_id': cid, 'chemistry': case['chemistry'],
            'source_pdb_sha256': sha(pdb), 'source_metadata_sha256': sha(meta),
            'source_manifest_sha256': next(x['manifest_sha256'] for x in M['source_batches']
                                           if x['batch'] == batch),
            'reference_format_sha256': M['reference_input_sha256'],
            'crosslink': cross, 'native_disulfides': case['source_disulfides'],
            'heavy_atom_count': len(atoms)}
    prov['input_sha256'] = sha(temp / 'input.json')
    prov['template_cif_sha256'] = sha(temp / 'template.cif')
    dump(temp / 'provenance.json', prov)
    files = {name: sha(temp / name) for name in ('input.json', 'reference.json',
             'template.cif', 'userCCD.cif', 'provenance.json')}
    result = {'status': 'INPUT_READY', 'case_id': cid, 'batch': batch,
              'input_sha256': files['input.json'], 'files': files}
    dump(temp / 'INPUT_READY.json', result)
    temp.rename(target)
    return result

def main():
    (ROOT / 'cases_v2').mkdir(exist_ok=True)
    (ROOT / 'cases_work_v2').mkdir(exist_ok=True)
    (ROOT / 'prep_failures').mkdir(exist_ok=True)
    counts = Counter()
    for n, item in enumerate(M['cases'], 1):
        cid = item['case_id']
        if cid in PILOT:
            counts['pilot_reuse'] += 1
            continue
        try:
            build(item)
            counts['input_ready'] += 1
        except Exception as exc:
            counts['prep_failed'] += 1
            dump(ROOT / 'prep_failures' / f'{cid}.json',
                 {'case_id': cid, 'error': str(exc), 'traceback': traceback.format_exc()})
        if n % 50 == 0:
            print('INPUT_PROGRESS', n, '/', len(M['cases']), dict(counts), flush=True)
    summary = {'status': 'INPUT_PREPARATION_AUDITED', 'input_revision': 2,
               'counts': dict(counts),
               'total': len(M['cases'])}
    dump(ROOT / 'input_preparation_summary_v2.json', summary)
    print('INPUT_PREPARATION_AUDITED', dict(counts), flush=True)

if __name__ == '__main__':
    main()
