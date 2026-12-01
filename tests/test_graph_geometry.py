"""Retained graph-helper checks, independent of the current generation route.

Historical geometry utilities are tested directly without authorizing the old
whole-peptide backend through configuration normalization or loading runtimes.
"""
import copy
from pathlib import Path
from types import SimpleNamespace
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from staplefold.backends.graph_template import geometry_spec, staple_geometry
from staplefold.backends.template import geometry
from staplefold.chemistry import graph_hash
from staplefold.io import read_json


def registered_graph(order=1):
    atoms = [{"index": i, "name": "C" + str(i), "residue": 1, "stereo": "N"}
             for i in range(4)]
    bridge = {"atoms": [1, 2], "order": order, "kind": "staple"}
    if order == 2:
        bridge.update(stereo="E", stereo_neighbors=[0, 3])
    return {"atoms": atoms, "residues": [{"position": 1, "ccd": "SYN"}],
            "net_charge": 0,
            "bonds": [{"atoms": [0, 1], "order": 1, "kind": "within"},
                      bridge, {"atoms": [2, 3], "order": 1, "kind": "within"}]}


def topology(spec):
    atoms = [SimpleNamespace(idx=i, atomic_number=6, bond_partners=[]) for i in range(4)]
    bonds = []
    for bond in spec["bonds"]:
        a, b = [atoms[i] for i in bond["atoms"]]
        a.bond_partners.append(b)
        b.bond_partners.append(a)
        bonds.append(SimpleNamespace(atom1=a, atom2=b, type=SimpleNamespace(req=1.)))
    angle = SimpleNamespace(atom1=atoms[0], atom2=atoms[1], atom3=atoms[2],
                            type=SimpleNamespace(theteq=90.))
    return SimpleNamespace(atoms=atoms, bonds=bonds, angles=[angle])


class RegisteredGraphGeometry(unittest.TestCase):
    def test_archived_9gf9_single_bridge_needs_no_new_helper_metadata(self):
        config = read_json(ROOT / "cases/9GF9/case.json")
        spec = read_json(ROOT / "cases/9GF9" / config["chemistry"])
        self.assertNotIn("staple", spec)
        result = staple_geometry(spec, config["peptide"]["crosslink"])
        self.assertEqual(result["endpoint_indices"], [50, 79])
        self.assertIsNone(result["expected_alkene_EZ"])

    def test_geometry_spec_uses_authoritative_single_bond(self):
        spec = registered_graph()
        spec["staple"] = {"order": 2, "stereo": "E", "stereo_neighbors": [999, 998]}
        result = geometry_spec(topology(spec), spec, np.zeros((4, 3)))
        self.assertEqual(result["endpoint_indices"], [1, 2])
        self.assertNotIn("alkene_torsion", result)

    def test_double_staple_builds_ordered_torsion(self):
        spec = registered_graph(2)
        result = geometry_spec(topology(spec), spec, np.zeros((4, 3)), {"stereo": "E"})
        self.assertEqual(result["alkene_torsion"], [0, 1, 2, 3])
        trans = np.array([[[0., 1., 0.], [0., 0., 0.], [1., 0., 0.], [1., -1., 0.]]])
        self.assertEqual(geometry(trans, result)["alkene_EZ_first"], "E")
        cis = trans.copy()
        cis[0, 3, 1] = 1.
        self.assertEqual(geometry(cis, result)["alkene_EZ_first"], "Z")

    def test_invalid_double_staple_metadata_is_rejected(self):
        invalid = [({"stereo": None}, "E/Z stereo"),
                   ({"stereo_neighbors": None}, "valid stereo_neighbors"),
                   ({"stereo_neighbors": [0, 999]}, "valid stereo_neighbors"),
                   ({"stereo_neighbors": [True, 3]}, "valid stereo_neighbors"),
                   ({"stereo_neighbors": [1, 3]}, "must be distinct"),
                   ({"stereo_neighbors": [3, 0]}, "endpoint order and adjacency")]
        for changes, error in invalid:
            with self.subTest(changes=changes):
                spec = registered_graph(2)
                spec["bonds"][1].update(changes)
                with self.assertRaisesRegex(ValueError, error):
                    staple_geometry(spec)

    def test_requested_stereo_must_match_audited_bond(self):
        with self.assertRaisesRegex(ValueError, "differs from requested crosslink"):
            staple_geometry(registered_graph(2), {"stereo": "Z"})

    def test_unhashed_top_level_metadata_cannot_supply_stereo(self):
        spec = registered_graph(2)
        spec["staple"] = dict(spec["bonds"][1])
        del spec["bonds"][1]["stereo"]
        with self.assertRaisesRegex(ValueError, "audited E/Z stereo"):
            staple_geometry(spec)

    def test_stereo_metadata_is_bound_to_parameter_audit_hash(self):
        spec = registered_graph(2)
        changed = copy.deepcopy(spec)
        changed["bonds"][1]["stereo"] = "Z"
        self.assertNotEqual(graph_hash(spec), graph_hash(changed))


if __name__ == "__main__":
    unittest.main()
