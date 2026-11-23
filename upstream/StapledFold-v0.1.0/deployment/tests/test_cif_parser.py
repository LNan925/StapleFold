"""Exercise the actual compiled AF3 parser when installed (Linux deployment)."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location('validate_outputs', Path(__file__).parents[1] / 'validate_outputs.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)
try:
    from alphafold3.cpp import cif_dict
except ImportError:
    cif_dict = None


@unittest.skipIf(cif_dict is None, 'Compiled AF3 parser unavailable on this machine')
class CifParserTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / 'model.cif'

    def cif(self, metadata='first timestamp', x='1.0'):
        return ("# AF3 legal terms comment\n# More comments\n\ndata_example\n"
                f"_software.version '{metadata}'\nloop_\n_atom_site.id\n"
                "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
                f"1 {x} 2.0 3.0\n#\n")

    def test_legal_preamble_and_timestamp_independence(self):
        self.path.write_text(self.cif())
        signature = v.parse_cif(self.path)
        self.path.write_text(self.cif('later timestamp'))
        self.assertEqual(signature, v.parse_cif(self.path))

    def test_nonfinite_coordinates_rejected(self):
        self.path.write_text(self.cif(x='nan'))
        with self.assertRaises(ValueError): v.parse_cif(self.path)

    def test_no_atoms_rejected(self):
        self.path.write_text('data_empty\n_entry.id empty\n')
        with self.assertRaises(ValueError): v.parse_cif(self.path)


if __name__ == '__main__':
    unittest.main()
