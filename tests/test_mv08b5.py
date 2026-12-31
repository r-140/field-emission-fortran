"""MV-08B.5 geometry controls, independent checks and held-out predictions."""
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev02_field import panels
from ev04 import cap_barrier
from ev04_barrier import sphere_image, sphere_plane_image
from ev06_planar import ACCEL
from ev06d_transport import RingField
from mv08b import read, LAWS
from mv08b5 import ARCHIVE, GAP, GeometryPair, bias, geometry
from mv08b5_barrier import images
from mv08b5_report import audit, audit_roots, checks, interpolator, validate_predictions
from mv08b5_transport import Kernel, compile_kernel, ray


class GeometryStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=read(ARCHIVE/'runs.csv')
        cls.roots=read(ARCHIVE/'crossings.csv')
        cls.trials=read(ARCHIVE/'trials.csv')

    def test_base_contour_and_radius(self):
        for x,y in zip(panels(32),panels(32,**geometry(4,400))):
            np.testing.assert_array_equal(x,y)
        r,z=panels(32,**geometry(6,200))
        self.assertAlmostEqual(z[-1],-1200)
        np.testing.assert_allclose(np.hypot(r[:33],z[:33]+6),6)

    def test_live_vacuum_currents_for_small_cap(self):
        # Exercise the actual contour → profile → image → ring current path.
        m=GeometryPair(3,200)
        v=bias(3,200)
        for law in LAWS:
            ref=next(r for r in self.rows if r['run_id']==f'b5-r3-a200-{law}')
            flux,flank,_=m.emission(law,v*m.s.field[:3*m.n],lambda:v*m.unit[:,1:])
            np.testing.assert_allclose(flux.sum()+flank,float(ref['laplace_current_na']),
                                       rtol=2e-7,atol=0)

    def test_images_follow_geometry(self):
        x=np.geomspace(.01,2.,13)
        for radius in (3.,4.,6.):
            bare=cap_barrier('both',8.,1.,lambda x:8*x,None,4.5,radius=radius)
            np.testing.assert_allclose(bare(x),4.5-8*x+sphere_image(x,radius))
            np.testing.assert_allclose(images(x,radius,.85),
                                       sphere_plane_image(x,.85,radius,GAP),rtol=1e-11)

    def test_eight_branches_recover_b4(self):
        audit(self.rows)

    def test_mismatch_and_unresolved_rejected(self):
        for key,value in [('height_nm',123.),('poisson_status','failed'),
                          ('voltage_v',2.),('charge_residual',.002)]:
            with self.subTest(key=key),self.assertRaises(ValueError):
                audit([{**self.rows[0],key:value}]+self.rows[1:])

    def test_reserved_points_excluded(self):
        with self.assertRaises(ValueError):
            interpolator(self.rows,'fn','laplace')
        fit=interpolator([r for r in self.rows if r['study']=='grid'],'fn','laplace')
        with self.assertRaises(ValueError):
            fit(7,400)
        p=validate_predictions(self.rows)
        self.assertEqual(len(p),16)
        self.assertEqual({r['law'] for r in p},set(LAWS))
        self.assertEqual(sum(r['actual_pass'] for r in p),10)
        self.assertTrue(all(r['predicted_pass']==r['actual_pass'] for r in p))
        self.assertLess(max(abs(r['rel_p']) for r in p),.037)

    def test_holdout_value_cannot_change_fit(self):
        key='poisson_current_na'
        changed=[{**r,key:float(r[key])*2} if r['study']=='holdout' else r for r in self.rows]
        for x,y in zip(validate_predictions(self.rows),validate_predictions(changed)):
            self.assertEqual(x['predicted_poisson_na'],y['predicted_poisson_na'])
            self.assertNotEqual(x['actual_excess'],y['actual_excess'])

    def test_crossings_and_direct_trials(self):
        audit_roots(self.roots,self.trials)
        self.assertTrue(all(5.10<float(r['radius_nm'])<5.14 for r in self.roots))
        with self.assertRaises(ValueError):
            audit_roots([{**self.roots[0],'lo_error':.055}]+self.roots[1:],self.trials)
        with self.assertRaises(ValueError):
            audit_roots(self.roots,self.trials[:-1])

    def test_independent_comparisons(self):
        tr=read(ARCHIVE/'transport.csv')
        bar=read(ARCHIVE/'barriers.csv')
        checks(self.rows,tr,bar)
        self.assertLess(max(abs(float(t['rel_poisson_current_na'])) for t in tr),4e-6)
        self.assertLess(max(abs(float(b['rel_er'])) for b in bar),1e-6)
        with self.assertRaises(ValueError):
            checks(self.rows,[{**tr[0],'energy_v':1.}]+tr[1:],bar)

    def test_constant_field_flight(self):
        # The analytic time begins at the offset, with finite launch speed.
        e,z0=2.,.16
        _,_,dt,r,t,err=ray(lambda r,z:e*np.asarray(z).reshape(-1),
                           np.array([3.,z0]),np.array([0.,1.]),12,lambda r,z:True,2e-4)
        self.assertAlmostEqual(t,np.sqrt(2/(ACCEL*e))*(np.sqrt(GAP)-np.sqrt(z0)),places=8)
        self.assertAlmostEqual(sum(dt),t)
        self.assertAlmostEqual(r,3.)
        self.assertLess(err,1e-7)

    @unittest.skipUnless(shutil.which(os.environ.get('FC','gfortran')),'Fortran compiler needed')
    def test_fortran_ring_potential(self):
        with tempfile.TemporaryDirectory() as tmp:
            kernel=Kernel(compile_kernel(Path(tmp)))
            r=np.array([0.,-2.,2.,3.])
            z=np.array([2.,3.,3.,GAP])
            data=([2.,.5],[3.,-4.],[.12,0.],[.4,2.])
            result=kernel.potential(26.,*data)(r,z)
            np.testing.assert_allclose(result,RingField(GAP,26.,*data).drop(r,z),rtol=1e-13)
            self.assertAlmostEqual(result[-1],26.)
            np.testing.assert_allclose(kernel.potential(26.,[],[],[],[])(r,z),26.)


if __name__=='__main__':
    unittest.main()
