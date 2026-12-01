from pathlib import Path
import sys,tempfile,unittest
import numpy as np
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'src'))
from staplefold.backends.template import temporal_qc,geometry,issues
class ThermalGeometry(unittest.TestCase):
    def setup_case(self):
        x=np.tile(np.array([[0.,0.,0.],[1.5,0.,0.],[1.5,1.,0.]])[None],(5000,1,1))
        spec={'heavy_bonds':[[0,1,1.5]],'local_angles':[{'indices':[0,1,2],'theteq':90.}],'chirality':[],'guanidine_planes':[],'nonbonded_pairs':[],'endpoint_indices':[0,1],'expected_alkene_EZ':None}
        return x,spec
    def decide(self,x,spec,policy="thermal"):
        with tempfile.TemporaryDirectory() as temp:return temporal_qc(x,spec,Path(temp),1000,policy)
    def test_default_retains_strict_heavy_bond_limit(self):
        x,spec=self.setup_case();x[[1200,3400],0,0]=-.22
        with tempfile.TemporaryDirectory() as temp:r=temporal_qc(x,spec,Path(temp),1000)
        self.assertIn('heavy_bond_max_A',r['hold_reasons'])
        self.assertEqual(r['temporal_bond_policy'],'strict')

    def test_postburn_window_is_checked_independently(self):
        x,spec=self.setup_case();x[1000:4600:80,0,0]=-.22
        r=self.decide(x,spec)
        self.assertNotIn('all_temporal_geometry',r['hold_reasons'])
        self.assertIn('postburn_temporal_geometry',r['hold_reasons'])

    def test_unknown_policy_fails_explicitly(self):
        x,spec=self.setup_case()
        with self.assertRaisesRegex(ValueError,'Unknown temporal_bond_policy'):
            self.decide(x,spec,'unknown')

    def test_brief_thermal_alert_is_recorded(self):
        x,spec=self.setup_case();x[[1200,3400],0,0]=-.22;r=self.decide(x,spec)
        self.assertEqual(r['hold_reasons'],[]);self.assertEqual(r['heavy_bond_windows']['all']['flagged_frames'],2)
        self.assertEqual(r['temporal_bond_policy'],'thermal')
    def test_sustained_and_frequent_alerts_still_fail(self):
        x,spec=self.setup_case();x[1200:1206,0,0]=-.22
        self.assertIn('all_temporal_geometry',self.decide(x,spec)['hold_reasons'])
        x,spec=self.setup_case();x[::50,0,0]=-.22
        self.assertIn('all_temporal_geometry',self.decide(x,spec)['hold_reasons'])
    def test_one_gross_bond_error_still_fails(self):
        x,spec=self.setup_case();x[1200,0,0]=-.35
        for policy in ['strict','thermal']:
            self.assertIn('gross_heavy_bond_limit',self.decide(x,spec,policy)['hold_reasons'])
    def test_minimized_template_uses_stricter_original_limit(self):
        x,spec=self.setup_case();x[0,0,0]=-.12
        self.assertIn('heavy_bond_max_A',issues(geometry(x[:1],spec),True))
if __name__=='__main__':unittest.main()
