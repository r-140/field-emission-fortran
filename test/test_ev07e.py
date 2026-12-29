"""EV-07E synthetic profile, local energy reference and archived controls."""
import csv
from pathlib import Path
from types import SimpleNamespace
import sys
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev02_field import panels
from ev06d_transport import MovingModel,retrace,ACCEL
from ev07e import CASES,MEAN,LOW,HIGH,LocalizedMoving,work_map,resolved_case,lobe_area

class TestEV07E(unittest.TestCase):
    def test_equal_mean_bounds_and_area(self):
        for n in (64,96):
            r,z=panels(n);area=2*np.pi*(r[1:]+r[:-1])/2*np.hypot(np.diff(r),np.diff(z))
            s=SimpleNamespace(area=area,field=np.zeros(4*n))
            for case in CASES:
                phi=work_map(s,n,case)
                self.assertAlmostEqual(np.average(phi[:n],weights=area[:n]),MEAN,places=12)
                self.assertGreaterEqual(phi.min(),LOW-1e-12)
                self.assertLessEqual(phi.max(),HIGH+1e-12)
                np.testing.assert_array_equal(phi[n:],MEAN)
            a=[lobe_area(s,n,work_map(s,n,c),resolved_case(s,n,c)) for c in ('wide','equal15','equal30')]
            np.testing.assert_allclose(a,a[0],rtol=1e-9)
            self.assertLess(resolved_case(s,n,'equal30').width_nm,resolved_case(s,n,'equal15').width_nm)

    def test_retrace_energy_origin_and_gauge(self):
        class Linear:
            gap=5.
            def __init__(self,offset):self.offset=offset
            def drop(self,r,z):return 4*z+.2*r+self.offset
            def gradient(self,r,z):return np.tile([.2,4.],(len(r),1))
        starts=np.array([[.2,.16],[.7,.16]])
        normals=np.tile([0.,1.],(2,1))
        surface=.2*starts[:,0]
        guess=np.full(2,(np.sqrt(2*ACCEL*4*5)-np.sqrt(2*ACCEL*4*.16))/(4*ACCEL))
        a=retrace(Linear(0),starts,normals,guess,12,surface_drop=surface)
        b=retrace(Linear(3),starts,normals,guess,12,surface_drop=surface+3)
        np.testing.assert_allclose(a.flight,guess,rtol=1e-7)
        for key in ('r','z','flight','dt','impact_r'):
            np.testing.assert_allclose(getattr(a,key),getattr(b,key),rtol=1e-10,atol=1e-10)
        self.assertLess(max(a.energy_error,b.energy_error),1e-7)

    def test_moving_patch_field_and_uniform_limit(self):
        m=LocalizedMoving(5,32,8,12,.16,.12);p=m.paths
        q=np.zeros_like(p.r);v=25.;r=np.array([.3,1.,2.]);z=np.array([.3,2.,5.])
        m.configure_case('uniform')
        _,_,a,_=m.electrostatics(v,p.r,p.z,q)
        _,_,b,_=MovingModel.electrostatics(m,v,p.r,p.z,q)
        np.testing.assert_allclose(a.drop(r,z),b.drop(r,z),atol=1e-12)
        np.testing.assert_allclose(m.launch_surface_drop(),0.)
        m.configure_case('base')
        _,_,a,boundary=m.electrostatics(v,p.r,p.z,q)
        self.assertLess(boundary,1e-10)
        self.assertAlmostEqual(a.drop(r,z)[-1],v,places=10)
        self.assertGreater(np.max(abs(a.drop(r,z)-b.drop(r,z))),1e-3)
        picks=[np.flatnonzero(m.membership==j)[np.sum(m.membership==j)//2] for j in range(m.groups)]
        np.testing.assert_allclose(m.launch_surface_drop(),MEAN-m.phi_map[picks])
        self.assertLess(m.patch_field[0],0.)

    def test_archived_results(self):
        path=ROOT/'experiments/ev07e'
        def rows(name):
            with (path/name).open() as f:return list(csv.DictReader(f))
        for name,count in [('scan.csv',102),('mesh96.csv',24),
                           ('matched-area.csv',36),('matched-area-mesh96.csv',36)]:
            data=rows(name);self.assertEqual(len(data),count)
            for r in data:
                self.assertEqual(r['status'],'ok')
                self.assertAlmostEqual(float(r['phi_mean_ev']),MEAN,places=8)
                self.assertAlmostEqual(float(r['unmasked_at_target_na'])*float(r['required_fraction']),10.,places=7)
        for name,count in [('transport.csv',16),('transport-g24.csv',2)]:
            data=rows(name);self.assertEqual(len(data),count)
            for r in data:
                for key in ('fixed_status','moving_status','path_control_status'):
                    self.assertEqual(r[key],'ok')
                self.assertLess(float(r['energy_error_v'])/float(r['vacuum_v']),5e-5)
                self.assertLess(float(r['flux_balance']),1e-12)
                self.assertAlmostEqual(float(r['poisson_na'])/float(r['fixed_na']),float(r['moving_to_fixed']),places=8)

if __name__=='__main__':unittest.main()
