"""Planar Poisson, trajectory controls, and checked-in EV-06 outputs."""
import csv
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.constants import epsilon_0
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev02_field import panels,surface_matrix,solve_surface
from ev06_planar import (ACCEL,child_langmuir,profile_x,transport_ratio,
                         log_emission,solve_planar,uniform_charge_fd)
from ev06_tip import COULOMB_EV_NM,ballistic,gradient,ring_kernel,Model


class Plane:
    gap=10.
    def drop(self,r,z):
        return np.asarray(z)/self.gap


def read(name):
    with (ROOT/'experiments/ev06'/name).open() as f:
        return list(csv.DictReader(f))


class TestEV06(unittest.TestCase):
    def test_uniform_charge_and_laplace(self):
        v,d=15.,20e-9
        for rho in (0.,-5e4):
            for n in (16,64,256):
                x=np.linspace(0,d,n+1)
                exact=v*x/d+rho*x*(d-x)/(2*epsilon_0)
                actual=uniform_charge_fd(v,d,rho,n)
                np.testing.assert_allclose(actual,exact,atol=1e-10)
                # One-sided quadratic derivative is exact for this solution.
                f=(-3*actual[0]+4*actual[1]-actual[2])/(2*d/n)
                self.assertAlmostEqual(f/(v/d+rho*d/(2*epsilon_0)),1.,places=9)

    def test_cl_and_intermediate_profiles(self):
        self.assertAlmostEqual(transport_ratio(0.),1.)
        self.assertAlmostEqual(transport_ratio(1.),0.)
        u=np.linspace(0.,1.,51)
        np.testing.assert_allclose(profile_x(u,0.),u**.75,atol=1e-12)
        np.testing.assert_allclose(profile_x(u,1.),u,atol=1e-12)
        for t in (.1,.25,.5,.75,.9):
            j=transport_ratio(t)
            raw=quad(lambda u:1/np.sqrt(t*t+16*j/9*np.sqrt(u)),0.,1.,epsabs=1e-11)[0]
            self.assertAlmostEqual(raw,1.,places=10)
            self.assertAlmostEqual(float(profile_x(1.,t)),1.,places=10)

    def test_self_consistency_and_weak_limit(self):
        for law in ('fn','planar_mg','energy_resolved'):
            for f,gap in ((1.,5.),(5.,80.),(8.,500.)):
                a=solve_planar(f*gap,gap,4.5,law)
                self.assertGreaterEqual(a['relative_error'],0.)
                self.assertLessEqual(a['j_poisson_over_cl'],1.)
                self.assertAlmostEqual(a['j_poisson_over_cl'],transport_ratio(a['theta']),places=12)
                self.assertAlmostEqual(a['log_poisson'],log_emission(a['theta']*f,4.5,law),places=11)
        a=solve_planar(5.,5.,4.5,'planar_mg')
        weak=16/27*np.exp(a['log_laplace'])/a['jcl_a_m2']
        self.assertAlmostEqual(a['field_deficit']/weak,1.,places=5)

    def test_ballistic_planar_flight_and_energy(self):
        s=Plane();z0=.16
        p=np.array([.5,z0]);v0=np.sqrt(2*ACCEL*z0/s.gap)
        np.testing.assert_allclose(gradient(s,*p),[0.,1/s.gap],atol=1e-12)
        sol=ballistic(s,p,[0.,v0])
        self.assertTrue(sol.success)
        t=sol.t_events[0][0]
        exact=(np.sqrt(2*ACCEL)-v0)/(ACCEL/s.gap)
        self.assertAlmostEqual(t/exact,1.,places=8)
        y=sol.sol(np.linspace(0,t,20))
        np.testing.assert_allclose((y[2]**2+y[3]**2)/(2*ACCEL),s.drop(*y[:2]),rtol=1e-9)

    def test_bem_and_ring_plane_image(self):
        rn,zn=panels(16);a,area=surface_matrix(rn,zn,5)
        f,oldarea=solve_surface(rn,zn,5)
        np.testing.assert_allclose(a@f,1.,atol=1e-12)
        np.testing.assert_array_equal(area,oldarea)
        # Exact potential on symmetry axis for a point/ring, zero at plane.
        z=np.array([0.,1.,5.]);sr=np.array([2.]);sz=np.array([2.]);soft=.1
        exact=COULOMB_EV_NM*(1/np.sqrt(2.**2+(z-2)**2+soft**2)-
                             1/np.sqrt(2.**2+(z+2-10)**2+soft**2))
        np.testing.assert_allclose(ring_kernel(np.zeros_like(z),z,sr,sz,5.,soft)[:,0],exact,atol=1e-12)

    def test_coarse_bem_feedback(self):
        # Direct execution on a deliberately coarse small mesh; not a scored
        # model prediction. Check the charge response changes the barrier and
        # converges at a weak-to-moderate charge state.
        m=Model(5,n=24,groups=6,segments=12,launch=.2,soft=.15)
        self.assertLess(m.boundary_residual,1e-10)
        self.assertLess(m.paths.energy_error,1e-4)
        q=np.zeros(len(m.paths.r))
        g,flank,f=m.local('planar_mg',25.,q)
        wanted,_,_=m.deposit(25.,q,g)
        self.assertGreater(wanted.sum(),0.)
        self.assertGreater((m.induced@wanted)[0],0.)
        po=m.solve('planar_mg',25.)
        self.assertEqual(po['status'],'ok')
        self.assertLess(po['poisson_na'],po['initial_na'])
        self.assertLess(po['charge_residual'],2e-4)

    def test_saved_planar_and_geometry_rows(self):
        p=read('planar.csv')
        self.assertGreater(len(p),10000)
        for r in p[::29]:
            self.assertLessEqual(float(r['voltage_v']),5000.001)
            self.assertGreaterEqual(float(r['field_deficit']),0.)
            self.assertLessEqual(float(r['j_poisson_over_cl']),1.)
        self.assertTrue(all(r['x_over_d']!='' for r in read('profiles.csv')))
        checks=read('trajectory-checks.csv')
        self.assertGreaterEqual(len(checks),8)
        self.assertTrue(all(float(r['boundary_residual_v_per_e'])<1e-9 for r in checks))
        self.assertTrue(all(float(r['energy_error_v_at_1v'])<1e-4 for r in checks))
        rows=read('nanogap.csv')
        base=[r for r in rows if r['resolution']=='base']
        self.assertEqual(len(base),72)
        self.assertTrue(all(float(r['target_prescribed_charge_electrons'])>0 for r in base))
        for r in rows:
            if r['status'] in ('ok','strong_charge_frozen_path'):
                self.assertLess(float(r['charge_residual']),2e-4)
                self.assertLess(float(r['current_residual']),2e-4)
                self.assertGreater(float(r['poisson_na']),0)
            else:
                self.assertEqual(r['poisson_na'],'')
        self.assertGreater(sum(r['status']=='ok' for r in base),0)


if __name__=='__main__':
    unittest.main()
