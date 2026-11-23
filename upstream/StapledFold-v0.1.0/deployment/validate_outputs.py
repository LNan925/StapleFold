"""Check AF3 output completeness and parseability, not predictive accuracy."""
import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read_json(path):
    return json.loads(path.read_text(), parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))


def parse_cif(path):
    from alphafold3.cpp import cif_dict
    # Model CIFs are single-block files with AF3's legal-comment preamble.
    # The CCD multi-block parser requires data_ at byte zero and rejects them.
    blocks = {'model': cif_dict.from_string(path.read_bytes())}
    if not blocks:
        raise ValueError(f'No CIF blocks: {path}')
    count = 0
    atom_tables = []
    for block in blocks.values():
        coords = [block.get('_atom_site.Cartn_' + axis, ()) for axis in 'xyz']
        if len(set(map(len, coords))) != 1:
            raise ValueError(f'Unequal coordinate columns: {path}')
        count += len(coords[0])
        if not all(math.isfinite(float(x)) for col in coords for x in col):
            raise ValueError(f'Invalid atom coordinate: {path}')
        if coords[0]:
            atom_tables.append({k: list(v) for k, v in block.items() if k.startswith('_atom_site.')})
    if count == 0:
        raise ValueError(f'No atoms: {path}')
    # AF3 writes a fresh timestamp when serializing the top model; compare atoms,
    # not complete CIF bytes or metadata timestamps.
    return hashlib.sha256(json.dumps(atom_tables, sort_keys=True).encode()).hexdigest()


def validate(input_path, output_dir, samples=5, cif_parser=parse_cif):
    raw = read_json(input_path)
    seeds = raw['modelSeeds']
    if not seeds or len(set(seeds)) != len(seeds) or any(type(s) is not int for s in seeds):
        raise ValueError('Invalid or duplicate modelSeeds')
    if samples < 1:
        raise ValueError('samples must be positive')
    expected = {(s, i) for s in seeds for i in range(samples)}
    ranking_files = list(output_dir.rglob('*_ranking_scores.csv'))
    if len(ranking_files) != 1:
        raise ValueError(f'Expected one job ranking CSV, found {len(ranking_files)}')
    ranking = ranking_files[0]
    job = ranking.name.removesuffix('_ranking_scores.csv')
    job_dir = ranking.parent
    with ranking.open(newline='') as f:
        rows = list(csv.DictReader(f))
    pairs = [(int(r['seed']), int(r['sample'])) for r in rows]
    if len(pairs) != len(expected) or set(pairs) != expected:
        raise ValueError('Missing, duplicate or unexpected ranking rows')
    scores = {pair: float(row['ranking_score']) for pair, row in zip(pairs, rows)}
    if not all(math.isfinite(v) for v in scores.values()):
        raise ValueError('Non-finite ranking score')
    actual_dirs = {p.name for p in job_dir.iterdir() if p.is_dir() and re.fullmatch(r'seed-\d+_sample-\d+', p.name)}
    if actual_dirs != {f'seed-{s}_sample-{i}' for s, i in expected}:
        raise ValueError('Sample directory set differs from expected seeds/samples')
    hashes = {}

    def check_triplet(directory, prefix):
        paths = [directory / (prefix + suffix) for suffix in
                 ('model.cif', 'summary_confidences.json', 'confidences.json')]
        for p in paths:
            if not p.is_file() or p.stat().st_size == 0:
                raise ValueError(f'Missing/empty output: {p}')
        atom_signature = cif_parser(paths[0])
        summary, confidence = map(read_json, paths[1:])
        if not isinstance(summary, dict) or not summary or not isinstance(confidence, dict) or not confidence:
            raise ValueError(f'Empty or invalid confidence object: {directory}')
        score = float(summary['ranking_score'])
        if not math.isfinite(score):
            raise ValueError('Non-finite confidence score')
        for p in paths:
            hashes[str(p.relative_to(output_dir))] = sha256(p)
        return score, atom_signature, paths

    sample_models = {}
    for s, i in sorted(expected):
        score, atom_signature, paths = check_triplet(job_dir / f'seed-{s}_sample-{i}', f'{job}_seed-{s}_sample-{i}_')
        # AF3 summary JSON rounds numerical values to two decimals; CSV does not.
        if not math.isclose(score, scores[s, i], rel_tol=0, abs_tol=0.00500001):
            raise ValueError(f'Ranking/summary mismatch for seed {s} sample {i}')
        sample_models[s, i] = atom_signature
    top_score, top_signature, top_paths = check_triplet(job_dir, job + '_')
    best_score = max(scores.values())
    if not math.isclose(top_score, best_score, rel_tol=0, abs_tol=0.00500001):
        raise ValueError('Top summary does not match maximum ranking score')
    best_hashes = {sample_models[p] for p, score in scores.items() if score == best_score}
    if top_signature not in best_hashes:
        raise ValueError('Top CIF does not match a best-ranked sample')
    terms = job_dir / 'TERMS_OF_USE.md'
    if not terms.is_file() or terms.stat().st_size == 0:
        raise ValueError('Output terms missing')
    for p in (ranking, terms):
        hashes[str(p.relative_to(output_dir))] = sha256(p)
    return dict(status='STAPLEDFOLD_OUTPUT_INTEGRITY_PASS', sample_models=len(expected),
                seeds=seeds, samples_per_seed=samples, input_sha256=sha256(input_path),
                checks='File completeness, CIF coordinates, JSON, ranking and top-model consistency',
                geometry_or_accuracy_validated=False, files=hashes)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--report', type=Path, required=True)
    ap.add_argument('--samples', type=int, default=5)
    a = ap.parse_args()
    # Do not leave a stale success marker or overwrite a prior validation report.
    if a.report.exists():
        raise SystemExit('Choose a new report path; existing report preserved')
    try:
        result = validate(a.input, a.output, a.samples)
    except Exception as exc:
        a.report.write_text(json.dumps({'status': 'FAIL', 'error': str(exc)}, indent=2) + '\n')
        raise
    a.report.write_text(json.dumps(result, indent=2) + '\n')
    print(result['status'])


if __name__ == '__main__':
    main()
