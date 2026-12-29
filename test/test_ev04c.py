"""Numerical and analytic EV-04C controls without a Fortran compiler."""
import csv
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import PchipInterpolator

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev02_field import panels
from ev03_reference import currents
from ev04 import cap_barrier
from ev04_barrier import BarrierDomain, PHI, WKB, isolated_barrier, quadrature
from ev04_potential import surface
from ev04c_supply import (curved_supply, exact_sech_transmission, planar_supply,
                          shifted_actions, supply)


class TestEV04C(unittest.TestCase):
    def test_linear_action_parabolic_top(self):
        for g in (0.,3.,1000.):
            s=supply(g,2.,lambda e:g+2*e,band=40.)
            np.testing.assert_allclose(s.ratios[[0,2]],1.,rtol=1e-10)
            expected=quad(lambda u:u*np.exp(-u)/(1+np.exp(-g-u)),0,80)[0]
            np.testing.assert_allclose(s.ratios[[1,3]],expected,rtol=1e-10)
        s=supply(0.,2.,lambda e:2*e,band=40.)
        self.assertAlmostEqual(s.ratios[3],np.pi**2/12,places=10)

    def test_planar_mg_baseline_and_refinement(self):
        for f in (1.,3.,5.,8.,10.,13.8):
            a=planar_supply(f)
            b=planar_supply(f,order=64)
            self.assertAlmostEqual(np.exp(a.log_mg)*1e-9/
                                    currents(f,np.array([1.]),np.array([1.]))[1],1.,places=9)
            np.testing.assert_allclose(a.ratios,b.ratios,rtol=1e-7)
            self.assertGreaterEqual(a.ratios[2],a.ratios[3])
            self.assertLessEqual(a.tail_bound,1e-6)

    def test_shifted_actions_against_individual_roots(self):
        barrier,xmax=isolated_barrier(5.,4.,'both')
        xmax=100.
        eps=np.array([.01,.1,.5,1.])
        actual=shifted_actions(barrier,quadrature(barrier,xmax),xmax,eps)
        expected=[WKB*np.sum(q.weights*np.sqrt(q.values))
                  for q in (quadrature(lambda x:barrier(x)+e,xmax) for e in eps)]
        np.testing.assert_allclose(actual,expected,rtol=1e-9)
        self.assertTrue(np.all(np.diff(actual)>0))

    def test_isolated_sphere_refinement_and_planar_limit(self):
        for f in (3.,5.,8.,10.):
            barrier,_=isolated_barrier(f,4.,'both')
            a=curved_supply(f,PHI,barrier,400.)
            b=curved_supply(f,PHI,barrier,400.,order=64,action_order=128)
            np.testing.assert_allclose(a.ratios,b.ratios,rtol=1e-6)
            barrier,_=isolated_barrier(f,1e5,'both')
            c=curved_supply(f,PHI,barrier,100.)
            np.testing.assert_allclose(c.ratios,planar_supply(f).ratios,rtol=5e-5)

    def test_unresolved_tail_not_silently_discarded(self):
        with self.assertRaisesRegex(BarrierDomain,'unresolved_energy_tail'):
            supply(1.,1.,lambda e:1+e,available=.1)
        with self.assertRaisesRegex(BarrierDomain,'nonmonotone_energy_action'):
            supply(1.,1.,lambda e:1-e)

    def test_sech_action_and_exact_top_control(self):
        for width in (.1,.25,.5,1.):
            for energy in (.1,.5,.9):
                xmax=width*np.arccosh(np.sqrt(1/energy))
                g=2*WKB*quad(lambda x:np.sqrt(max(0,1/np.cosh(x/width)**2-energy)),0,xmax)[0]
                self.assertAlmostEqual(g,np.pi*WKB*width*(1-np.sqrt(energy)),places=8)
                t=exact_sech_transmission(energy,1.,width)
                self.assertTrue(0<t<1)
        self.assertGreater(abs(exact_sech_transmission(1.,1.,.1)-.5),.1)
        self.assertLess(abs(exact_sech_transmission(1.,1.,1.)-.5),
                        abs(exact_sech_transmission(1.,1.,.1)-.5))

    def test_exact_sech_against_schrodinger_scattering(self):
        # Integrate the normal stationary Schrodinger equation backwards from
        # a unit transmitted wave; extract the incident plane-wave amplitude.
        # This checks the analytic transmission independently, without WKB.
        for width in (.1,.5,1.):
            for energy in (.1,.5,.99,1.):
                scale=(WKB*width/2)**2
                k=np.sqrt(scale*energy)
                def rhs(z,y):
                    return [y[1],scale*(1/np.cosh(z)**2-energy)*y[0]]
                result=solve_ivp(rhs,(16.,-16.),[1.+0j,1j*k],method='DOP853',
                                 rtol=2e-10,atol=2e-12)
                self.assertTrue(result.success)
                psi,dpsi=result.y[:,-1]
                incident=(psi+dpsi/(1j*k))/2
                numeric=1/abs(incident)**2
                np.testing.assert_allclose(numeric,exact_sech_transmission(energy,1.,width),rtol=2e-8)

    def test_actual_cap_profile_and_energy_refinement(self):
        n=128
        for gap,voltage in ((5,27.492),(80,56.7724)):
            s=surface(*panels(n),gap,16); fine=surface(*panels(n),gap,32)
            for j in (0,32,64,127):
                plane=(gap-s.z[j])/s.nz[j] if s.nz[j]>0 else np.inf
                end=min(32.,.9*plane)
                def profile(sol,count):
                    grid=np.r_[0.,np.geomspace(.04,end,count)]
                    dx=sol.drop(sol.r[j]+sol.nr[j]*grid[1:],sol.z[j]+sol.nz[j]*grid[1:])
                    return PchipInterpolator(grid,np.r_[0.,dx],extrapolate=False)
                f=voltage*s.field[j]
                a=curved_supply(f,PHI,cap_barrier('both',f,voltage,profile(s,129),None),end)
                barrier=cap_barrier('both',f,voltage,profile(fine,257),None)
                b=curved_supply(f,PHI,barrier,end,order=64,action_order=128)
                c=curved_supply(f,PHI,barrier,end,band=5.,order=64,action_order=128)
                self.assertLess(abs(np.exp(a.log_mg-b.log_mg)*a.ratios[3]/b.ratios[3]-1),.01)
                self.assertLess(abs(c.ratios[3]/b.ratios[3]-1),.001)

    def test_checked_in_nanogap_baseline(self):
        with (ROOT/'experiments/ev04/comparison.csv').open() as f:
            old={(r['gap_nm'],r['mesh'],r['target_na']):float(r['current_na'])
                 for r in csv.DictReader(f) if r['mode']=='both_anode'}
        with (ROOT/'experiments/ev04c/nanogap.csv').open() as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),48)
        valid=0
        for row in rows:
            if row['status']!='ok':
                continue
            valid+=1
            key=row['gap_nm'],row['mesh'],row['target_na']
            self.assertAlmostEqual(float(row['mg_na'])/old[key],1.,places=7)
            self.assertGreater(float(row['nonlinear_exp_na']),float(row['nonlinear_kemble_na']))
        self.assertGreater(valid,0)


if __name__=='__main__':
    unittest.main()
