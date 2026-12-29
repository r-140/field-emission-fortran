"""EV-05 circuit, independent model controls and calibration separation."""
import csv
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev05 import (CONTACT, R_SHANK, RHO_W, RADIUS, THETA, HEIGHT, FLANK_SLOPE,
                  fit_losses, load_curves, operating, shank_resistance, split, terminal)
from ev05_curve import Curve, Direct, LAWS, CURVE_TOL, previous_points


def read(name):
    with (ROOT/'experiments/ev05'/name).open() as f:
        return list(csv.DictReader(f))


class TestEV05(unittest.TestCase):
    def test_contact_sign_and_units(self):
        self.assertAlmostEqual(CONTACT,.6)
        self.assertAlmostEqual(terminal(10.,CONTACT,1e9,2.),12.6)
        self.assertAlmostEqual(terminal(10.,0.,0.,2.),10.)
        self.assertAlmostEqual(terminal(10.,0.,R_SHANK,50.)-10.,1.3954830528e-6,places=12)

    def test_shank_against_integral(self):
        neck=RADIUS*np.sin(THETA)*1e-9
        length=(HEIGHT-RADIUS*(1-np.cos(THETA)))*1e-9
        exact=quad(lambda z:RHO_W/(np.pi*(neck+FLANK_SLOPE*z)**2),0,length,epsabs=1e-10)[0]
        self.assertAlmostEqual(shank_resistance()/exact,1.,places=10)
        self.assertAlmostEqual(shank_resistance(slope=0.)/(RHO_W*length/(np.pi*neck**2)),1.,places=12)

    def test_analytic_curve_and_circuit(self):
        # ln I is exactly linear in reciprocal voltage in this mathematical
        # control; its inverse can be found analytically.
        v=np.array([5.,10.,15.,20.])
        c=Curve(v,np.exp(10-50/v))
        for x in (6.,9.,12.,18.):
            expected=np.exp(10-50/x)
            self.assertAlmostEqual(c(x)/expected,1.,places=12)
            self.assertAlmostEqual(c.inverse(expected),x,places=9)
            # Construct a circuit operating point using the independent law.
            for r in (0.,1e6,1e9):
                applied=terminal(x,.6,r,expected)
                status,root,current=operating(c,applied,.6,r)
                self.assertEqual(status,0)
                self.assertAlmostEqual(root,x,places=9)
                self.assertAlmostEqual(current/expected,1.,places=9)
        self.assertEqual(operating(c,4.,0.,0.)[0],1)
        self.assertEqual(operating(c,21.,0.,0.)[0],1)
        self.assertEqual(operating(c,10.,0.,-1.)[0],2)
        with self.assertRaises(ValueError): c(4.)
        with self.assertRaises(ValueError): c.inverse(1e10)
        with self.assertRaises(ValueError): Curve(v,np.array([1.,2.,1.,3.]))

    def test_feedback_monotonicity(self):
        v=np.array([5.,10.,15.,20.])
        c=Curve(v,np.exp(10-50/v))
        a=[operating(c,15.,.6,r) for r in (0.,1e6,1e8,1e9)]
        self.assertTrue(all(s==0 for s,_,_ in a))
        self.assertTrue(all(x[1]>y[1] and x[2]>y[2] for x,y in zip(a,a[1:])))
        self.assertLess(operating(c,15.,.6,0.)[2],operating(c,15.,0.,0.)[2])

    def test_fit_does_not_read_holdout(self):
        rows=[]
        for gap in (5,10,20,50,80):
            for target in (2,10,50):
                training=split(gap,target)
                rows.append(dict(split=training,target_na=target,vacuum_v=10.,
                                 measured_v=10.+.6+.25*target))
        (delta,r),(delta2,r2)=fit_losses(rows)
        np.testing.assert_allclose([delta,r,delta2,r2],[.6,2.5e8,.6,2.5e8],rtol=1e-12)
        for row in rows:
            if row['split']!='train':
                row['measured_v']+=1000.
        self.assertEqual(fit_losses(rows),((delta,r),(delta2,r2)))

    def test_checked_in_curves_and_original_baselines(self):
        curves=load_curves(ROOT/'experiments/ev05/curves.csv')
        self.assertEqual(len(curves),48)
        for (gap,mesh,v),old in previous_points().items():
            for law,value in zip(LAWS,old):
                self.assertAlmostEqual(curves[gap,mesh,law](v)/value,1.,places=7)
        checks=read('curve-checks.csv')
        self.assertTrue(all(float(r['max_relative_error'])<=CURVE_TOL for r in checks))
        # One check per final interval, for both meshes and all gaps.
        self.assertEqual(len(checks),sum(len(curves[g,n,LAWS[0]].voltage)-1
                                        for g,n,law in curves if law==LAWS[0]))

    def test_direct_out_of_node_validation(self):
        # Check actual inverse crossings and no-fit operating points using
        # a direct BEM action/energy evaluation, not interpolation or old CSVs.
        curves=load_curves(ROOT/'experiments/ev05/curves.csv')
        for gap,vm in ((5,27.492),(80,56.7724)):
            direct=Direct(gap,128)
            c=curves[gap,128,'energy_resolved']
            v=c.inverse(10.)
            np.testing.assert_allclose(direct(v),[curves[gap,128,l](v) for l in LAWS],rtol=.007)
            status,v,_=operating(c,vm,CONTACT,R_SHANK)
            self.assertEqual(status,0)
            np.testing.assert_allclose(direct(v),[curves[gap,128,l](v) for l in LAWS],rtol=.007)

    def test_checked_in_operating_points_and_splits(self):
        ops=read('operating.csv')
        self.assertEqual(len(ops),1296)
        for r in ops:
            if r['status']=='ok':
                self.assertLess(abs(float(r['circuit_residual_v'])),1e-7)
                self.assertGreater(float(r['predicted_na']),0)
            else:
                self.assertEqual(r['status'],'outside_curve')
                self.assertEqual(r['predicted_na'],'')
                self.assertIn(r['bound_type'],('upper','lower'))
                self.assertGreater(float(r['bound_na']),0)
        for law in LAWS:
            rows=[r for r in ops if r['mesh']=='128' and r['law']==law and r['scenario']=='contact_shank']
            self.assertEqual(sum(r['split']=='train' for r in rows),6)
            self.assertEqual(sum(r['split']!='train' for r in rows),18)
            self.assertTrue(all(r['status']=='ok' for r in rows))
            self.assertTrue(all(float(r['required_offset_v'])>CONTACT for r in rows))


if __name__=='__main__':
    unittest.main()
