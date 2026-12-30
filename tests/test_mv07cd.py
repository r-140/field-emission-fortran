"""Checks of diagnostics and matched-tip pairing for MV-07C/D."""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.constants import c

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'viz'))
from mv07_planar import compare
from mv07cd_planar import (profile,empty_profile,slopes,perturb)
from mv07_tip import pair_rows,refinement


class PlanarProfiles(unittest.TestCase):
    def setUp(self):
        self.v=392152.7967
        self.gap=30000.
        self.phi=4.55
        self.p=compare(self.v/self.gap,self.gap,self.phi,'relativistic_ideal',128)
        self.x=np.linspace(0,1,21)

    def test_profile_boundaries_and_field(self):
        p=profile(self.v,self.gap,self.p['theta_mg'],np.exp(self.p['log_pm']),self.x)
        self.assertEqual(p['u'][0],0.)
        self.assertEqual(p['u'][-1],1.)
        self.assertTrue(np.all(np.diff(p['u'])>0))
        self.assertTrue(np.all(p['u'][1:-1]<self.x[1:-1]))
        self.assertAlmostEqual(p['field'][0],self.v/self.gap*self.p['theta_mg'],places=12)
        self.assertTrue(np.isnan(p['rho'][0]))
        self.assertTrue(np.all(p['rho'][1:]<0))
        self.assertLess(p['speed'][-1],c)

    def test_independent_cell_charge(self):
        p=profile(self.v,self.gap,self.p['theta_mg'],np.exp(self.p['log_pm']),self.x)
        np.testing.assert_allclose(p['cell_charge'][1:],p['cell_flight_charge'][1:],rtol=1e-10)
        self.assertLess(p['charge_error'],1e-10)
        self.assertAlmostEqual(p['sheet_charge'],p['charge'][-1],places=13)

    def test_laplace_has_no_source_but_ignores_beam_charge(self):
        p=empty_profile(self.v,self.gap,np.exp(self.p['log_lf']),self.x)
        np.testing.assert_array_equal(p['u'],self.x)
        np.testing.assert_array_equal(p['rho'],np.zeros_like(self.x))
        self.assertEqual(p['sheet_charge'],0.)
        self.assertGreater(p['ignored_sheet_charge'],0.)
        self.assertLess(p['ignored_density'][1],0.)

    def test_slopes_independently_on_linear_voltage(self):
        eta,unc=slopes(self.v,self.gap,self.phi)
        plus=compare((self.v+5)/self.gap,self.gap,self.phi,'relativistic_ideal',128)
        minus=compare((self.v-5)/self.gap,self.gap,self.phi,'relativistic_ideal',128)
        for k,m in enumerate(('lf','lm','pf','pm')):
            derivative=(np.exp(plus['log_'+m])-np.exp(minus['log_'+m]))/10
            predicted=eta[k]*np.exp(self.p['log_'+m])/self.v
            self.assertLess(abs(derivative/predicted-1),1e-6)
        self.assertLess(np.max(unc),1e-8)
        self.assertGreater(eta[0]/eta[3],3.)

    def test_out_of_domain_bias_has_no_invented_error(self):
        base=dict(gap_nm=20000.,phi_ev=4.6,voltage_v=277710.9826)
        r=perturb(base,base['gap_nm'],base['phi_ev'],base['voltage_v']*1.01)
        self.assertEqual(r['fixed_bias_status'],'outside_examined_domain')
        self.assertTrue(np.isnan(r['signed_current_error']))


class MatchedTip(unittest.TestCase):
    def row(self,law):
        return dict(gap_nm=5,mesh=32,groups=6,segments=12,launch_nm=.16,soft_nm=.12,
                    rtol=1e-7,max_step=.12,tolerance=2e-4,voltage_v=25,phi_ev=4.5,
                    nominal_first_ring_v_nm=10,source='test',law=law,status='ok',
                    laplace_na=100 if law=='fn' else 1000,poisson_na=50 if law=='fn' else 100,
                    laplace_first_ring_v_nm=10,field_v_nm=5,
                    laplace_effective_area_nm2=1,poisson_effective_area_nm2=2,
                    laplace_spot_rms_nm=3,poisson_spot_rms_nm=4,charge_electrons=.5)

    def test_pair_decomposition_and_flags(self):
        r=pair_rows([self.row('fn'),self.row('planar_mg')])[0]
        self.assertAlmostEqual(r['g'],0.)
        self.assertAlmostEqual(r['log_barrier_laplace']+r['log_vacuum_mg'],r['g'])
        self.assertTrue(r['cancellation_candidate_5pct'])
        self.assertEqual(r['lf_pm_first_ring_field_error'],1.)

    def test_voltage_mismatch(self):
        a,b=self.row('fn'),self.row('planar_mg')
        b['voltage_v']=24.
        with self.assertRaisesRegex(ValueError,'not a matched'):
            pair_rows([a,b])

    def test_refinement_preserves_voltage_and_unresolved_status(self):
        a,b=self.row('fn'),self.row('planar_mg')
        a.update(gap_nm=80,nominal_first_ring_v_nm=13)
        b.update(gap_nm=80,nominal_first_ring_v_nm=13)
        p=pair_rows([a,b])[0]
        q=dict(p,mesh=64,status='unresolved')
        self.assertEqual(refinement([p,q])['status'],'unresolved')
        q['voltage_v']=24.
        with self.assertRaisesRegex(ValueError,'changed vacuum voltage'):
            refinement([p,q])

    def test_unresolved_is_not_zero_current(self):
        a,b=self.row('fn'),self.row('planar_mg')
        b['status']='unconverged'
        del b['poisson_na']
        r=pair_rows([a,b])[0]
        self.assertEqual(r['status'],'unresolved')
        self.assertNotIn('g',r)


if __name__=='__main__':unittest.main()
