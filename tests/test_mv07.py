"""Regression controls for MV-07 classical/relativistic reference models."""
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.constants import c,epsilon_0,electron_mass,elementary_charge

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'viz'))
from ev06_planar import child_langmuir,solve_planar
from mv07_transport import REST_V,momentum,cl_current,solve_relativistic,conservation
from mv07_planar import (compare,matching_theta,classical_match_log_gap,relativistic_match_gap,
                          scan,crossings,intervals,bounds)


class RelativisticPlanar(unittest.TestCase):
    def test_energy_momentum(self):
        v=870000.
        p=momentum(v)
        gamma=np.sqrt(1+(p/(electron_mass*c))**2)
        self.assertAlmostEqual((gamma-1)*REST_V/v,1.,places=13)

    def test_classical_cl_limit(self):
        self.assertAlmostEqual(cl_current(1.,100)/child_langmuir(1.,100),1.,places=6)

    def test_ultrarelativistic_cl_limit(self):
        v=1e8*REST_V;d=100.
        limit=2*epsilon_0*c*v/(d*1e-9)**2
        self.assertLess(abs(cl_current(v,d)/limit-1),.001)

    def test_classical_finite_emission_limit(self):
        for law in ('fn','planar_mg'):
            a=solve_planar(40.,5.,4.5,law)
            b=solve_relativistic(40.,5.,4.5,law)
            self.assertLess(abs(np.expm1(a['log_poisson']-b['log_poisson'])),1e-4)

    def test_conservation_and_quadrature(self):
        for law in ('fn','planar_mg'):
            a=solve_relativistic(390000.,30000.,4.55,law,64)
            b=solve_relativistic(390000.,30000.,4.55,law,128)
            self.assertAlmostEqual(a['log_poisson'],b['log_poisson'],places=9)
            w,q,flight,sheet=conservation(390000.,30000.,a['theta'],np.exp(a['log_poisson']))
            self.assertLess(abs(w),1e-10)
            self.assertLess(abs(q),1e-10)
            self.assertGreater(flight,0)
            self.assertGreater(sheet,0)

    def test_weak_charge_limit(self):
        a=compare(1.,5.,4.5,'relativistic_ideal')
        self.assertLess(abs(a['interaction']),1e-12)

    def test_inverse_exact_cancellation(self):
        f,phi=13.,4.5
        d,status=relativistic_match_gap(f,phi)
        self.assertEqual(status,'root')
        self.assertLess(d,np.exp(classical_match_log_gap(f,phi)))
        a=compare(f,d,phi,'relativistic_ideal')
        self.assertLess(abs(a['g']),1e-9)
        self.assertAlmostEqual(a['theta_mg'],matching_theta(f,phi)[0],places=10)
        self.assertAlmostEqual(a['g'],a['log_barrier_laplace']+a['log_vacuum_mg'],places=12)
        self.assertAlmostEqual(a['g'],a['log_barrier_poisson']+a['log_vacuum_fn'],places=12)
        self.assertTrue(a['cancellation_candidate_5pct'])
        self.assertGreater(a['fn_current_error'],1.)

    def test_inverse_outside_domain(self):
        d,status=relativistic_match_gap(8.,4.5)
        self.assertIsNone(d)
        self.assertEqual(status,'above_gap_domain')

    def test_domain_cap(self):
        self.assertEqual(bounds('classical',10000,4.5),(.25,.5))
        self.assertEqual(bounds('relativistic_ideal',1e6,4.5),(.25,1.))


class CrossingSearch(unittest.TestCase):
    def test_tangency(self):
        f=lambda x:(x-.12345)**2
        nodes=scan(f,0.,1.,21)
        ans=crossings(f,nodes)
        self.assertEqual(len(ans),1)
        self.assertAlmostEqual(ans[0],.12345,places=7)

    def test_hidden_double_crossing(self):
        f=lambda x:(x-.12345)**2-1e-6
        ans=crossings(f,scan(f,0.,1.,21))
        self.assertEqual(len(ans),2)
        self.assertAlmostEqual(ans[0],.12245,places=8)
        self.assertAlmostEqual(ans[1],.12445,places=8)

    def test_asymmetric_relative_error_interval(self):
        f=lambda x:x
        ans=intervals(f,scan(f,-1.,1.,41),.05,-1.,1.)
        self.assertEqual(len(ans),1)
        self.assertAlmostEqual(ans[0][0],np.log(.95),places=10)
        self.assertAlmostEqual(ans[0][1],np.log(1.05),places=10)


if __name__=='__main__': unittest.main()
