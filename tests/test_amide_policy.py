from pathlib import Path
import sys,unittest
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from staplefold.backends.graph_template import peptide_bond_definitions,peptide_omega_metrics,validate_final_peptide_omega

def graph(tertiary=False):
    atoms=[{'index':0,'residue':1,'name':'CA'}, {'index':1,'residue':1,'name':'C'}, {'index':2,'residue':2,'name':'N'}, {'index':3,'residue':2,'name':'CA'}]
    bonds=[{'atoms':[0,1]}, {'atoms':[1,2]}, {'atoms':[2,3]}]
    if tertiary:atoms.append({'index':4,'residue':2,'name':'CD'});bonds.append({'atoms':[2,4]})
    return {'atoms':atoms,'bonds':bonds,'residues':[{},{}]}

class AmidePolicy(unittest.TestCase):
    def test_cis_secondary_rejected_but_cis_tertiary_reported(self):
        cis=np.array([[0.,1.,0.],[0.,0.,0.],[1.,0.,0.],[1.,1.,0.]])
        secondary=peptide_omega_metrics(cis,graph())
        tertiary=peptide_omega_metrics(np.vstack([cis,[2.,-1.,0.]]),graph(True))
        self.assertEqual(secondary['cis_peptide_events'],1)
        self.assertEqual(secondary['unexpected_cis_peptide_events'],1)
        self.assertEqual(tertiary['cis_peptide_events'],1)
        self.assertEqual(tertiary['unexpected_cis_peptide_events'],0)
        with self.assertRaisesRegex(ValueError,'secondary peptide amide'):
            validate_final_peptide_omega(secondary)
        validate_final_peptide_omega(tertiary)
    def test_brief_boundary_crossing_is_not_a_stable_cis_state(self):
        def coords(angle):
            theta=np.deg2rad(angle)
            return np.array([[0.,1.,0.],[0.,0.,0.],[1.,0.,0.],[1.,np.cos(theta),np.sin(theta)]])
        x=np.tile(coords(180)[None],(5000,1,1));x[2300]=coords(85)
        r=peptide_omega_metrics(x,graph())
        self.assertEqual(r['unexpected_cis_peptide_events'],1)
        self.assertEqual(r['unexpected_cis_hold_reasons'],[])
        x[2300]=coords(20)
        self.assertTrue(peptide_omega_metrics(x,graph())['unexpected_cis_hold_reasons'])
        x=np.tile(coords(180)[None],(5000,1,1));x[2300:2306]=coords(85)
        self.assertTrue(peptide_omega_metrics(x,graph())['unexpected_cis_hold_reasons'])

    def test_final_tertiary_requires_a_planar_basin(self):
        x=np.array([[0.,1.,0.],[0.,0.,0.],[1.,0.,0.],[1.,-1.,0.],[2.,-1.,0.]])
        validate_final_peptide_omega(peptide_omega_metrics(x,graph(True)))
        x[3]=[1.,0.,1.]
        twisted=peptide_omega_metrics(x,graph(True))
        self.assertAlmostEqual(twisted['amide_planarity_max_deviation_deg'],90.)
        with self.assertRaisesRegex(ValueError,'planar-cis or planar-trans'):
            validate_final_peptide_omega(twisted)

    def test_final_secondary_requires_trans_even_outside_cis_basin(self):
        theta=np.deg2rad(120)
        x=np.array([[0.,1.,0.],[0.,0.,0.],[1.,0.,0.],[1.,np.cos(theta),np.sin(theta)]])
        twisted=peptide_omega_metrics(x,graph())
        self.assertEqual(twisted['unexpected_cis_peptide_events'],0)
        with self.assertRaisesRegex(ValueError,'secondary peptide amide'):
            validate_final_peptide_omega(twisted)

    def test_invalid_coordinates_fail_explicitly(self):
        for xyz in [np.zeros((0,4,3)),np.zeros((3,3))]:
            with self.assertRaisesRegex(ValueError,'coordinate shape'):
                peptide_omega_metrics(xyz,graph())
        xyz=np.zeros((4,3));xyz[0,0]=np.nan
        with self.assertRaisesRegex(ValueError,'Nonfinite'):
            peptide_omega_metrics(xyz,graph())
        with self.assertRaisesRegex(ValueError,'degenerate backbone'):
            peptide_omega_metrics(np.zeros((4,3)),graph())

    def test_trans_secondary_and_disconnected_residues(self):
        trans=np.array([[0.,1.,0.],[0.,0.,0.],[1.,0.,0.],[1.,-1.,0.]])
        self.assertEqual(peptide_omega_metrics(trans,graph())['unexpected_cis_peptide_events'],0)
        validate_final_peptide_omega(peptide_omega_metrics(trans,graph()))
        g=graph();g['bonds']=[{'atoms':[0,1]},{'atoms':[2,3]}]
        self.assertEqual(peptide_bond_definitions(g),[])

if __name__=='__main__':unittest.main()
