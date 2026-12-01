import csv
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location('validate_outputs', Path(__file__).parents[1] / 'validate_outputs.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)


class OutputTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.input = self.root / 'input.json'
        self.input.write_text(json.dumps({'modelSeeds': [1, 2]}))
        self.output = self.root / 'predictions'
        self.job = self.output / 'case'
        self.job.mkdir(parents=True)
        self.rows = [(1, 0, 0.5), (1, 1, 0.6), (2, 0, 0.7), (2, 1, 0.8)]
        for s, i, score in self.rows:
            self.triplet(self.job / f'seed-{s}_sample-{i}', f'case_seed-{s}_sample-{i}_', score)
        self.triplet(self.job, 'case_', 0.8)
        (self.job / 'TERMS_OF_USE.md').write_text('terms')
        self.write_ranking(self.rows)

    def triplet(self, directory, prefix, score):
        directory.mkdir(exist_ok=True)
        (directory / (prefix + 'model.cif')).write_text('synthetic-cif-' + str(score))
        (directory / (prefix + 'summary_confidences.json')).write_text(json.dumps({'ranking_score': score}))
        (directory / (prefix + 'confidences.json')).write_text('{"atom_plddts": [80]}')

    def write_ranking(self, rows):
        with (self.job / 'case_ranking_scores.csv').open('w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['seed', 'sample', 'ranking_score'])
            w.writerows(rows)

    def validate(self, parser=lambda p: p.read_text()):
        return v.validate(self.input, self.output, 2, parser)

    def test_complete(self):
        self.assertEqual(self.validate()['sample_models'], 4)

    def test_missing_sample(self):
        (self.job / 'seed-1_sample-0/case_seed-1_sample-0_model.cif').unlink()
        with self.assertRaises(ValueError): self.validate()

    def test_duplicate_ranking(self):
        self.write_ranking(self.rows[:-1] + [self.rows[0]])
        with self.assertRaises(ValueError): self.validate()

    def test_invalid_json(self):
        (self.job / 'case_confidences.json').write_text('{broken')
        with self.assertRaises(ValueError): self.validate()

    def test_wrong_best_model(self):
        (self.job / 'case_model.cif').write_text('wrong top structure')
        with self.assertRaises(ValueError): self.validate()

    def test_rank_mismatch(self):
        self.write_ranking([(1, 0, 0.1)] + self.rows[1:])
        with self.assertRaises(ValueError): self.validate()

    def test_parser_failure_propagates(self):
        def fail(path): raise ValueError('invalid CIF')
        with self.assertRaises(ValueError): self.validate(fail)

    def test_nonfinite_ranking(self):
        self.write_ranking([(1, 0, float('nan'))] + self.rows[1:])
        with self.assertRaises(ValueError): self.validate()

    def test_summary_rounding(self):
        self.write_ranking([(s, i, score + 0.001) for s, i, score in self.rows])
        self.assertEqual(self.validate()['sample_models'], 4)


if __name__ == '__main__':
    unittest.main()
