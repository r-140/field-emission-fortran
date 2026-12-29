"""EV-04 numerical and analytic controls, independently of an installed compiler."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'viz'))
from ev02_field import panels
from ev03_reference import currents
from ev04 import cap_barrier, image_profiles
from ev04_barrier import (BarrierDomain, PHI, Q, WKB, isolated_barrier, planar_image,
                          quadrature, reference_terms, sphere_drop, sphere_image, sphere_plane_image)
from ev04_potential import surface


class TestEV04(unittest.TestCase):
    def test_sphere_planar_limits(self):
        x=np.array([.08,.3,1.])
        np.testing.assert_allclose(sphere_drop(x,5.,1e8),5*x,rtol=1.1e-8)
        np.testing.assert_allclose(sphere_image(x,1e8),planar_image(x),rtol=1e-8)
        barrier,xmax=isolated_barrier(5.,1e6,'both')
        actual=reference_terms(5.,PHI,quadrature(barrier,xmax))
        planar,xmax=isolated_barrier(5.,1e6,'planar')
        expected=reference_terms(5.,PHI,quadrature(planar,xmax))
        np.testing.assert_allclose(actual,expected,rtol=3e-6)

    def test_planar_mg_regression(self):
        for f in (3.,5.,8.,10.):
            b,xmax=isolated_barrier(f,4.,'planar')
            quad=quadrature(b,xmax)
            terms=reference_terms(f,PHI,quad)
            self.assertAlmostEqual(np.exp(terms[2])*1e-9/currents(f,np.array([1.]),np.array([1.]))[1],1.,places=8)
            # Analytic Schottky-Nordheim roots for the planar control.
            fscaled=4*Q*f/PHI**2
            roots=PHI/(2*f)*np.array([1-np.sqrt(1-fscaled),1+np.sqrt(1-fscaled)])
            np.testing.assert_allclose([quad.inner,quad.outer],roots,rtol=1e-10)

    def test_energy_derivative_and_quadrature(self):
        f=5.
        barrier,xmax=isolated_barrier(f,4.,'both')
        quad=quadrature(barrier,xmax,64)
        g,t,lj=reference_terms(f,PHI,quad)
        refined=reference_terms(f,PHI,quadrature(barrier,xmax,128))
        np.testing.assert_allclose([g,t,lj],refined,rtol=1e-8)
        dh=1e-4
        gp=reference_terms(f,PHI,quadrature(lambda x:barrier(x)+dh,xmax))[0]
        gm=reference_terms(f,PHI,quadrature(lambda x:barrier(x)-dh,xmax))[0]
        self.assertAlmostEqual((gp-gm)/(2*dh)/(WKB*np.sqrt(PHI)/f),t,places=7)
        self.assertGreater(g,reference_terms(f,PHI,quadrature(*isolated_barrier(f,4.,'planar')))[0])

    def test_barrier_status(self):
        with self.assertRaisesRegex(BarrierDomain,'suppressed'):
            quadrature(*isolated_barrier(16.,4.,'planar'))
        with self.assertRaisesRegex(BarrierDomain,'unresolved'):
            quadrature(lambda x:PHI-2*np.asarray(x)-Q/np.asarray(x),.5)

    def test_sphere_plane_image_series(self):
        x=np.array([.08,.3,1.])
        for mu in (1.,.5,-.5):
            actual=sphere_plane_image(x,mu,4.,5.)
            self.assertTrue(np.all(actual<=sphere_image(x,4.)))
            np.testing.assert_allclose(actual,sphere_plane_image(x,mu,4.,5.,48),rtol=2e-8)
            np.testing.assert_allclose(sphere_plane_image(x,mu,4.,5.,48),
                                       sphere_plane_image(x,mu,4.,5.,96),rtol=1e-10)
            np.testing.assert_allclose(sphere_plane_image(x,mu,4.,1e6),sphere_image(x,4.),rtol=1e-6)
        # Approaching the anode along the pole recovers its planar singularity.
        self.assertAlmostEqual(sphere_plane_image(.0+4.999,1.,4.,5.)/(-Q/.001),1.,places=5)
        with self.assertRaises(ValueError):
            sphere_plane_image(5.,1.,4.,5.)

    def test_off_surface_sphere_potential(self):
        x=np.array([.08,.3,1.,3.])
        exact=x/(4+x)
        errors=[]
        # Exact exterior potential of an isolated unit-potential sphere.
        # The BEM contour consists of chords; test refinement of that error.
        for n in (128,256):
            theta=np.linspace(0,np.pi,n+1)
            r,z=4*np.sin(theta),4*np.cos(theta)
            s=surface(r,z,1e9,source_order=24)
            actual=s.drop(0*x,4+x)
            errors.append(np.max(abs(actual/exact-1)))
        self.assertLess(errors[1],1e-3)
        self.assertLess(errors[1],errors[0]/3)

    def test_actual_cap_profile_resolution(self):
        # Independent source quadrature and sampling density checks at both extremes
        # of the measured gap range and at multiple spherical-cap positions.
        n=128
        for gap,voltage in ((5,27.492),(80,56.7724)):
            s=surface(*panels(n),gap,16)
            fine=surface(*panels(n),gap,32)
            for j in (0,32,64,127):
                plane=(gap-s.z[j])/s.nz[j] if s.nz[j]>0 else np.inf
                end=min(32.,.9*plane)
                x=np.r_[0.,np.geomspace(.04,end,129)]
                def profile(sol,grid):
                    dx=sol.drop(sol.r[j]+sol.nr[j]*grid[1:],sol.z[j]+sol.nz[j]*grid[1:])
                    return PchipInterpolator(grid,np.r_[0.,dx],extrapolate=False)
                a=profile(s,x)
                b=profile(fine,np.r_[0.,np.geomspace(.04,end,257)])
                # Use exact isolated-sphere image to isolate external potential quadrature.
                f=voltage*s.field[j]
                qa=quadrature(cap_barrier('both',f,voltage,a,None),end,64)
                qb=quadrature(cap_barrier('both',f,voltage,b,None),end,128)
                # A current-density ratio independent of the numerical panel area.
                la=reference_terms(f,PHI,qa)[2]
                lb=reference_terms(f,PHI,qb)[2]
                self.assertLess(abs(np.expm1(la-lb)),.005)


if __name__=='__main__':
    unittest.main()
