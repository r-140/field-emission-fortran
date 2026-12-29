"""Nonuniform work-function regression and patch electrostatics."""
import csv
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07 import WorkFunctionModel
from ev07d import PatchModel,MEAN,LOW,HIGH,work_map,CASES
from ev05_curve import LAWS

class TestEV07D(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m=PatchModel(5,32,8,12,.16,.12)

    def test_equal_average_opposite_maps(self):
        m=self.m;n=m.n;s=m.s
        a,hi=work_map(s,n,'high_apex_patch')
        b,lo=work_map(s,n,'low_apex_patch')
        self.assertEqual(a,b);self.assertEqual(a,MEAN)
        self.assertAlmostEqual(np.average(hi[:n],weights=s.area[:n]),MEAN)
        self.assertAlmostEqual(np.average(lo[:n],weights=s.area[:n]),MEAN)
        np.testing.assert_allclose(hi+lo,2*MEAN,atol=1e-14)
        self.assertAlmostEqual(hi[0],HIGH);self.assertAlmostEqual(lo[0],LOW)
        np.testing.assert_array_equal(hi[n:],np.full(len(hi)-n,MEAN))

    def test_uniform_regression(self):
        m=self.m;m.configure('uniform_mean')
        b=WorkFunctionModel(5,32,8,12,.16,.12)
        q=np.zeros(len(m.paths.r));v=25.
        for law in LAWS:
            a=m.local_at(law,v,q,MEAN);ref=b.local_at(law,v,q,MEAN)
            np.testing.assert_allclose(a[0],ref[0],rtol=1e-12)
            self.assertAlmostEqual(a[1],ref[1],places=10)
            np.testing.assert_array_equal(a[2],ref[2])

    def test_patch_response_is_linear_and_finite(self):
        m=self.m
        m.configure('high_apex_patch')
        f=m.patch_field.copy();u=m.patch_profile.copy();p=m.patch_path.copy()
        self.assertGreater(f[0],0)
        self.assertLess(m.patch_boundary_residual,1e-10)
        self.assertLess(m.patch_field_sensitivity,.02)
        m.configure('low_apex_patch')
        np.testing.assert_allclose(m.patch_field,-f,rtol=1e-10,atol=1e-10)
        np.testing.assert_allclose(m.patch_profile,-u,rtol=1e-10,atol=1e-10)
        np.testing.assert_allclose(m.patch_path,-p,rtol=1e-10,atol=1e-10)

    def test_conditioned_diagnostic_matches_target(self):
        m=self.m
        for case in ('high_apex_patch','low_apex_patch'):
            a,rings=m.study('energy_resolved',27.492,10.,case)
            self.assertEqual(a['status'],'ok')
            self.assertAlmostEqual(a['required_fraction']*a['unmasked_at_target_na'],10.)
            self.assertLess(a['charge_residual'],2e-5)
            self.assertAlmostEqual(sum(r['normalized_flux'] for r in rings),a['cap_current_fraction'])
            self.assertGreater(a['effective_area_nm2'],0)
        self.assertLess(a['required_fraction'],1.)

    def test_saved_grid(self):
        with (ROOT/'experiments/ev07d/conditioned.csv').open() as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),144)
        self.assertEqual(len({(r['gap_nm'],r['case'],r['law']) for r in rows}),144)
        for r in rows:
            self.assertIn(r['case'],CASES)
            self.assertEqual(r['status'],'ok')
            self.assertAlmostEqual(float(r['unmasked_at_target_na'])*float(r['required_fraction']),10.,places=7)
            self.assertLess(abs(float(r['charge_apex_deficit'])),1e-4)

if __name__=='__main__':unittest.main()
