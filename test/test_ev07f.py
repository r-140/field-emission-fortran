"""Fourier BEM regression and non-axisymmetric patch controls."""
import csv
from pathlib import Path
import sys
import unittest
from types import SimpleNamespace
import numpy as np
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07f import (harmonics,FourierSurface,Vacuum3D,map_profile,CASES,
                   MEAN,CONTRAST,MODES,panels,grouped,emission)

class TestEV07F(unittest.TestCase):
    def test_modal_kernel_against_angular_integral(self):
        for r,z,s in [(3,.001,3),(3,.16,3),(.001,1,3),(1,3,2),(4,1,4),(0.,1.,3.)]:
            a=list(harmonics(r,z,s,MODES))
            b=[quad(lambda angle:s/(2*np.pi)*np.cos(m*angle)/
                    np.sqrt((r-s)**2+z*z+4*r*s*np.sin(angle/2)**2),
                    0,np.pi,epsabs=1e-12)[0] for m in range(MODES+1)]
            np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-11)

    def test_map_area_and_pole_regular_rotation(self):
        for n,k in [(48,24),(64,48)]:
            r,z=panels(n);area=2*np.pi*(r[1:]+r[:-1])/2*np.hypot(np.diff(r),np.diff(z))
            s=SimpleNamespace(area=area,field=np.zeros(4*n));a=area[:n,None]/k
            maps=[map_profile(s,n,k,c)[0] for c in CASES]
            for phi in maps:
                self.assertAlmostEqual(np.sum(a*phi[:n])/area[:n].sum(),MEAN,places=12)
                self.assertGreaterEqual(phi.min(),MEAN-CONTRAST-1e-12)
                self.assertLessEqual(phi.max(),MEAN+CONTRAST+1e-12)
                np.testing.assert_allclose(phi[n:],MEAN)
            l=[np.sum(a*np.maximum(MEAN-x[:n],0))/CONTRAST for x in maps[1:4]]
            np.testing.assert_allclose(l,l[0],rtol=1e-9)
            np.testing.assert_allclose(maps[4],np.roll(maps[2],k//4,axis=1),atol=1e-13)
            np.testing.assert_allclose(maps[3],np.roll(maps[3],k//2,axis=1),atol=1e-13)
            np.testing.assert_allclose(maps[5]+np.roll(maps[5],k//2,axis=1)-MEAN,maps[6],atol=1e-13)

    def test_vacuum_field_rotation_and_linearity(self):
        m=FourierSurface(5,24,16,samples=65)
        names=['uniform','ring','single','single_rotated','half_single','sum_pair']
        phi,width,w,res=m.solve_maps(names)
        self.assertLess(res.max(),1e-10)
        # Exact Dirichlet modal residual and grounded anode.
        xyz=np.array([[.6,.2,.4],[1.3,-.4,1.],[2.,1.,3.],[1.,2.,5.]])
        rot=xyz.copy();rot[:,0]=-xyz[:,1];rot[:,1]=xyz[:,0]
        field=Vacuum3D(m,25,w[:,:,2:3]);other=Vacuum3D(m,25,w[:,:,3:4])
        np.testing.assert_allclose(field.drop(xyz),other.drop(rot),atol=1e-10)
        grad=field.gradient(xyz);rotgrad=grad.copy();rotgrad[:,0]=-grad[:,1];rotgrad[:,1]=grad[:,0]
        np.testing.assert_allclose(other.gradient(rot),rotgrad,atol=1e-9)
        self.assertAlmostEqual(field.drop(xyz)[-1],25,places=11)
        h=.001
        for i in range(3):
            dx=np.eye(3)[i]*h
            numeric=(field.drop(xyz+dx)-field.drop(xyz-dx))/(2*h)
            np.testing.assert_allclose(grad[:,i],numeric,atol=2e-6,rtol=1e-4)
        one=Vacuum3D(m,25,w[:,:,4:5]);pair=Vacuum3D(m,25,w[:,:,5:6])
        uniform=Vacuum3D(m,25,w[:,:,0:1])
        opp=xyz.copy();opp[:,:2]*=-1
        np.testing.assert_allclose(pair.drop(xyz),one.drop(xyz)+one.drop(opp)-uniform.drop(xyz),atol=1e-10)
        # No spurious asymmetry in the old axisymmetric limit.
        axis=Vacuum3D(m,25,w[:,:,1:2])
        np.testing.assert_allclose(axis.drop(xyz),axis.drop(rot),atol=1e-11)
        current=np.full((3*m.n,m.k),1.)
        starts,normals,origin,flux,_,_=grouped(m,phi[0],current,6,8)
        self.assertAlmostEqual(flux.sum(),m.n*m.k)
        np.testing.assert_allclose(np.linalg.norm(normals,axis=1),1.,atol=1e-12)
        np.testing.assert_allclose(origin,0.)

    def test_native_modal_evaluator(self):
        import shutil
        import os
        import tempfile
        if not shutil.which(os.environ.get('CC','cc')):
            self.skipTest('C compiler unavailable')
        from ev07f_native import build,NativeFourier
        m=FourierSurface(5,24,16,samples=65)
        _,_,w,_=m.solve_maps(['pair'])
        r=np.array([0.,.15,1.3,3.,4.,8.,12.]);z=np.array([1.,.2,.6,1.4,.8,4.,5.])
        ref=m.potential_modes(r,z,w)[:,:,0]
        with tempfile.TemporaryDirectory() as d:
            native=NativeFourier(build(Path(d)/'fourier.so'),5,m.sr,m.sz,w[:,:,0])
            np.testing.assert_allclose(native.modes(r,z),ref,atol=2e-12,rtol=1e-8)

    def test_archived_cases(self):
        folder=ROOT/'experiments/ev07f'
        def rows(name):
            with (folder/name).open() as f:return list(csv.DictReader(f))
        for name,count in [('scan.csv',66),('mesh64.csv',42),('az48.csv',14),('path-scan.csv',14)]:
            data=rows(name);self.assertEqual(len(data),count)
            for r in data:
                self.assertEqual(r['status'],'ok')
                self.assertAlmostEqual(float(r['phi_mean_ev']),MEAN,places=8)
                self.assertLess(float(r['boundary_residual_v']),1e-9)
                if r['axis_rel_error']:self.assertLess(abs(float(r['axis_rel_error'])),2e-4)
        data=rows('paths.csv')
        self.assertEqual(len(data),8)
        for r in data:
            self.assertEqual(r['path_status'],'ok')
            self.assertLess(float(r['energy_error_v'])/float(r['vacuum_v']),5e-5)
        refined=rows('path-g12.csv');self.assertEqual(len(refined),1)
        self.assertEqual(refined[0]['path_status'],'ok')
        self.assertEqual(int(refined[0]['groups']),12)
        self.assertEqual(int(refined[0]['angular_groups']),8)
        pois=rows('axis-poisson.csv');self.assertEqual(len(pois),6)
        for r in pois:
            self.assertEqual(r['fixed_status'],'ok')
            self.assertEqual(r['moving_status'],'ok')
            self.assertEqual(r['path_control_status'],'ok')
        native=rows('paths-native.csv');self.assertEqual(len(native),8)
        for r in native:self.assertEqual(r['path_status'],'ok')
        points=rows('impacts.csv')
        natives=rows('impacts-native.csv')
        def key(x):return (x['gap_nm'],x['case'],x['group'],x['sector'])
        bykey={key(x):x for x in natives}
        self.assertEqual(len(points),len(bykey))
        for x in points:
            y=bykey[key(x)]
            dist=np.hypot(float(x['impact_x_nm'])-float(y['impact_x_nm']),
                          float(x['impact_y_nm'])-float(y['impact_y_nm']))
            self.assertLess(dist,1e-5)
        for r in data:
            q=sum(float(x['current_na']) for x in points if x['case']==r['case'] and x['gap_nm']==r['gap_nm'])
            self.assertAlmostEqual(q/float(r['cap_flux_na']),1.,places=8)
            if r['case'] in ('uniform','ring','pair'):
                self.assertLess(np.hypot(float(r['centroid_x_nm']),float(r['centroid_y_nm'])),1e-6)

if __name__=='__main__':unittest.main()
