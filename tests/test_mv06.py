"""Numerical controls for the MV-06 comparison; no expensive trajectory runs."""
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'viz'))
from ev03_reference import FN_A,FN_B,PHI
from ev04_barrier import BarrierDomain
from ev06_planar import solve_planar
from ev06_tip import LocalEmission
from mv06_planar import boundary, conservation, critical_gap_log_nm, error_at, upper_field
from mv06_tip import PairedModel
from mv06_report import compare_tips


class PlanarValidity(unittest.TestCase):
    def test_exact_current_and_field_boundaries(self):
        for law in ('fn','planar_mg'):
            for metric in ('current','field'):
                for tolerance in (.01,.05,.10):
                    f=7.
                    gap=np.exp(critical_gap_log_nm(f,4.5,law,metric,tolerance))
                    self.assertAlmostEqual(error_at(f,gap,4.5,law,metric),tolerance,places=10)

    def test_gap_partitions(self):
        roots,parts=boundary(100,4.5,'planar_mg','current',.05)
        self.assertEqual(len(roots),1)
        self.assertEqual([p['status'] for p in parts],['pass','fail'])
        self.assertAlmostEqual(parts[0]['field_hi_v_nm'],parts[1]['field_lo_v_nm'])
        self.assertAlmostEqual(error_at(roots[0],100,4.5,'planar_mg','current'),.05,places=10)

    def test_long_gap_is_truncated_not_universal_pass(self):
        self.assertEqual(upper_field(10000,4.5),.5)
        roots,parts=boundary(10000,4.5,'fn','field',.05)
        self.assertEqual(roots,[])
        self.assertEqual(parts[0]['field_hi_v_nm'],.5)

    def test_conservation(self):
        for law in ('fn','planar_mg'):
            v,d=700.,100.
            r=solve_planar(v,d,4.5,law)
            width,charge=conservation(v,d,r['theta'],r['j_poisson_over_cl'])
            self.assertLess(abs(width),1e-10)
            self.assertLess(abs(charge),1e-10)

    def test_weak_charge(self):
        r=solve_planar(5,5,4.5,'fn')
        self.assertLess(r['relative_error'],1e-12)
        self.assertGreater(r['field_deficit'],0)


class TipDecorator(unittest.TestCase):
    def setUp(self):
        self.model=PairedModel.__new__(PairedModel)
        self.model.n=2
        self.model.s=SimpleNamespace(area=np.arange(1.,7.))
        self.f=np.linspace(4,6,6)

    def test_ring_fn_units(self):
        cap,cone=self.model.local_rings('fn',self.f,lambda:self.fail('FN needs no profile'))
        f=self.f*1e9
        expected=FN_A/PHI*f*f*np.exp(-FN_B*PHI**1.5/f)*self.model.s.area*1e-9
        np.testing.assert_allclose(np.r_[cap,cone],expected,rtol=1e-13)

    def test_mg_is_unchanged(self):
        a=self.model.local_rings('planar_mg',self.f,lambda:None)
        b=LocalEmission.local_rings(self.model,'planar_mg',self.f,lambda:None)
        for x,y in zip(a,b):
            np.testing.assert_array_equal(x,y)

    def test_domain_guard(self):
        with self.assertRaises(BarrierDomain):
            self.model.local_rings('fn',self.f*10,lambda:None)

    def test_refinement_rejects_voltage_change(self):
        rows=[dict(gap_nm='5',nominal_first_ring_v_nm='8',law='fn',mesh=m,
                   voltage_v=v,status='ok') for m,v in [('32','20'),('64','20.1')]]
        with self.assertRaisesRegex(ValueError,'changed vacuum voltage'):
            compare_tips(rows)


if __name__=='__main__':
    unittest.main()
