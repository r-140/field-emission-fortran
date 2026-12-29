"""Work-function decorator, conditioned-current identity and legacy regression."""
import csv
import sys
from pathlib import Path
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'viz'))
from ev04 import cap_barrier
from ev03_reference import PHI
from ev05 import CONTACT,R_SHANK,WORK_AU_EV
from ev06_tip import Model
from ev07 import WorkFunctionModel,contact


class TestEV07(unittest.TestCase):
    def test_work_function_and_contact(self):
        x=np.array([.1,.4,1.])
        args=('both_anode',5.,1.,lambda x:5*x,lambda x:0*x)
        base=cap_barrier(*args)
        high=cap_barrier(*args,phi=5.44)
        np.testing.assert_allclose(high(x)-base(x),5.44-PHI,atol=1e-12)
        self.assertAlmostEqual(contact(PHI,'coupled'),CONTACT)
        self.assertAlmostEqual(contact(5.44,'coupled'),WORK_AU_EV-5.44)
        self.assertAlmostEqual(contact(5.44,'fixed'),CONTACT)

    def test_legacy_and_conditioned_identity(self):
        m=WorkFunctionModel(5,n=24,groups=6,segments=12,launch=.2,soft=.15)
        q=np.zeros(len(m.paths.r));v=25.
        # Default evaluator, with its original material parameter, is unchanged.
        a=Model.local(m,'planar_mg',v,q)
        b=m.local_at('planar_mg',v,q,PHI)
        np.testing.assert_array_equal(a[0],b[0]);self.assertEqual(a[1],b[1])
        for law in ('planar_mg','curved_mg','energy_resolved'):
            a=m.conditioned(law,25.,10.,PHI)
            self.assertEqual(a['status'],'ok')
            self.assertAlmostEqual(a['vacuum_v'],25-CONTACT-R_SHANK*1e-8)
            self.assertAlmostEqual(a['unmasked_at_target_na']*a['required_fraction'],10.)
            self.assertLess(a['charge_residual'],2e-5)
            self.assertGreater(a['required_fraction'],0.)
            self.assertLess(a['required_fraction'],1.)
        high=m.conditioned('planar_mg',25.,10.,5.44,'fixed')
        low=m.conditioned('planar_mg',25.,10.,PHI,'fixed')
        self.assertEqual(high['status'],'ok')
        self.assertLess(high['unmasked_at_target_na'],low['unmasked_at_target_na'])
        self.assertGreater(high['required_fraction'],low['required_fraction'])


    def test_checked_reference_and_inverse(self):
        path=Path(__file__).resolve().parents[1]/'experiments/ev07'
        with (path/'conditioned.csv').open() as f:
            a=list(csv.DictReader(f))
        self.assertEqual(len(a),72)
        self.assertEqual(len({(r['gap_nm'],r['target_na'],r['scenario'],r['law']) for r in a}),72)
        for r in a:
            self.assertEqual(r['status'],'ok')
            self.assertAlmostEqual(float(r['unmasked_at_target_na'])*float(r['required_fraction']),
                                   float(r['target_na']),places=7)
            self.assertLess(float(r['charge_residual']),2e-5)
        with (path/'extremes/inverse.csv').open() as f:
            roots=list(csv.DictReader(f))
        self.assertEqual(len(roots),6)
        for r in roots:
            self.assertEqual(r['inverse_status'],'root')
            self.assertGreater(float(r['required_phi_ev']),5.44)
            self.assertGreaterEqual(float(r['required_phi_ev']),float(r['lower_phi_ev']))
            self.assertLessEqual(float(r['required_phi_ev']),float(r['upper_phi_ev']))
        with (path/'extremes/conditioned.csv').open() as f:
            forward=list(csv.DictReader(f))
        self.assertEqual(len(forward),6)
        self.assertTrue(all(r['forward_status']=='ok' and float(r['forward_na'])>float(r['target_na'])
                            for r in forward))


if __name__=='__main__':
    unittest.main()
