"""Undefined geometry must not produce a false Z acceptance."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from staplefold.stereo_geometry import checked_dihedral


class StereoGeometry(unittest.TestCase):
    def test_valid_e_and_z_angles_remain_unchanged(self):
        for y, wanted in ((1.0, 0.0), (-1.0, 180.0)):
            xyz = [(0, 1, 0), (0, 0, 0), (1, 0, 0), (1, y, 0)]
            self.assertAlmostEqual(abs(checked_dihedral(xyz, [0, 1, 2, 3])), wanted)

    def test_ordinary_signed_angles_match_original_formula(self):
        import numpy as np
        rng = np.random.default_rng(401)
        for xyz in rng.normal(size=(50, 4, 3)):
            b0 = xyz[0] - xyz[1]
            b1 = xyz[2] - xyz[1]
            b2 = xyz[3] - xyz[2]
            b1 /= np.linalg.norm(b1)
            v = b0 - np.dot(b0, b1) * b1
            w = b2 - np.dot(b2, b1) * b1
            old = float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))
            self.assertAlmostEqual(checked_dihedral(xyz, [0, 1, 2, 3]), old, places=10)

    def test_repeated_invalid_or_boolean_indices_are_rejected(self):
        xyz = [(0, 1, 0), (0, 0, 0), (1, 0, 0), (1, 1, 0)]
        for ids in ([1, 1, 2, 2], [0, 1, 2, 4], [-1, 1, 2, 3],
                    [False, 1, 2, 3], [0.0, 1, 2, 3], [0, 1, 2]):
            with self.subTest(indices=ids), self.assertRaises(ValueError):
                checked_dihedral(xyz, ids)

    def test_collapsed_bonds_and_collinear_projections_are_rejected(self):
        examples = [
            [(0, 1, 0), (0, 0, 0), (0, 0, 0), (1, 1, 0)],
            [(-1, 0, 0), (0, 0, 0), (1, 0, 0), (1, 1, 0)],
            [(0, 1, 0), (0, 0, 0), (1, 0, 0), (2, 0, 0)],
            [(0, 0, 0), (0, 0, 0), (1, 0, 0), (1, 1, 0)],
        ]
        for xyz in examples:
            with self.subTest(coords=xyz), self.assertRaisesRegex(ValueError, "Degenerate"):
                checked_dihedral(xyz, [0, 1, 2, 3])

    def test_nonfinite_and_malformed_coordinates_are_rejected(self):
        for bad in (math.nan, math.inf, -math.inf):
            with self.subTest(value=bad), self.assertRaises(ValueError):
                checked_dihedral([(0, bad, 0), (0, 0, 0), (1, 0, 0), (1, 1, 0)], [0, 1, 2, 3])
        with self.assertRaises(ValueError):
            checked_dihedral([(0, 1), (0, 0, 0), (1, 0, 0), (1, 1, 0)], [0, 1, 2, 3])


if __name__ == "__main__":
    unittest.main()
