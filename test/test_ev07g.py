"""EV-07G Fourier-Poisson regression and archive checks."""
import csv
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import numpy as np
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07g import Model,Field,beam_sources,fejer,representatives,NA_FS_TO_ELECTRONS
from ev07g_native import Native,build
from ev07f import harmonics
from ev06_tip import COULOMB_EV_NM

class TestEV07G(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('cc'):raise unittest.SkipTest('C compiler unavailable')
        cls.tmp=tempfile.TemporaryDirectory()
        cls.native=Native(build(Path(cls.tmp.name)/'poisson.so'))
    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_fejer_and_soft_source(self):
        for m in (6,10,12):
            a=np.linspace(0,2*np.pi,2048,endpoint=False)
            f=fejer(m);kernel=1+2*np.cos(a[:,None]*np.arange(1,m+1))@f[1:]
            self.assertGreaterEqual(kernel.min(),-1e-12)
            self.assertAlmostEqual(kernel.mean(),1.,places=12)
        xyz=np.array([[1.2,.3,.5],[-.7,.2,1.3]])
        q=np.array([.3,.7]);r,z,soft,w=beam_sources(xyz,q,6,.12)
        self.assertAlmostEqual(w[0].real.sum(),COULOMB_EV_NM)
        # Rotation changes phases, never total represented electron count.
        rotated=xyz.copy();rotated[:,0]=-xyz[:,1];rotated[:,1]=xyz[:,0]
        _,_,_,b=beam_sources(rotated,q,6,.12)
        np.testing.assert_allclose(b,w*np.exp(-1j*np.pi/2*np.arange(7))[:,None],atol=1e-12)

    def test_native_soft_modes_and_derivatives(self):
        n=6;g=5.;r=np.array([.02,.15,.7,1.2,3.,4.]);z=np.array([.2,.5,1.2,2.,4.,5.])
        sr=np.array([.7,1.8,3.]);sz=np.array([.3,.8,2.]);soft=np.array([.12,.08,.2])
        w=np.ones((n+1,len(sr)),complex)
        got=self.native.evaluate(g,r,z,sr,sz,soft,w,True)
        for i in range(len(r)):
            a=harmonics(r[i],np.hypot(z[i]-sz,soft),sr,n)
            b=harmonics(r[i],np.hypot(z[i]+sz-2*g,soft),sr,n)
            expected=[np.sum(2*(aa-bb)/sr) for aa,bb in zip(a,b)]
            np.testing.assert_allclose(got[i,:,0].real,expected,atol=1e-11,rtol=1e-9)
        h=1e-5
        for direction in (0,1):
            dr=h if direction==0 else 0.;dz=h if direction==1 else 0.
            a=self.native.evaluate(g,r+dr,z+dz,sr,sz,soft,w)
            b=self.native.evaluate(g,r-dr,z-dz,sr,sz,soft,w)
            np.testing.assert_allclose((a[:,:,0]-b[:,:,0])/(2*h),got[:,:,direction+1],atol=5e-8,rtol=1e-7)
        np.testing.assert_allclose(got[-1,:,0],0.,atol=1e-13)
        # Independent direct angular quadrature near a narrow softened ring.
        q=np.array([2.]);zz=np.array([2.03]);s=np.array([2.]);zs=np.array([2.]);sf=np.array([.12])
        v=self.native.evaluate(g,q,zz,s,zs,sf,np.ones((11,1)),True)[0,:,0].real
        for m,x in enumerate(v):
            def integrand(a):
                sep=(q[0]-s[0])**2+4*q[0]*s[0]*np.sin(a/2)**2+sf[0]**2
                return np.cos(m*a)*(1/np.sqrt(sep+(zz[0]-zs[0])**2)-1/np.sqrt(sep+(zz[0]+zs[0]-2*g)**2))/np.pi
            self.assertAlmostEqual(x,quad(integrand,0,np.pi,epsabs=1e-12)[0],places=10)

    def test_zero_beam_boundary_and_symmetry_compression(self):
        model=Model(5,24,16,6,4,8,12,.12,self.native)
        for case in ('uniform','single','pair'):
            model.configure(case)
            # Physically mirrored charge quadrature nodes and group weights.
            keep,index,restore=representatives(model.groups,model.angular,case)
            seed=model.starts[keep,None,:]+np.linspace(.1,1.5,model.segments)[None,:,None]*np.array([0.,0.,1.])
            xyz=restore(seed)
            q=np.full(xyz.shape[:2],1e-4)
            r,z,soft,w=model.beam(xyz.reshape(-1,3),q.ravel())
            full=beam_sources(xyz.reshape(-1,3),q.ravel(),model.mm,.12)
            pts=np.array([.1,1.,2.,3.]);zz=np.array([.2,.3,2.,5.])
            a=self.native.evaluate(5,pts,zz,r,z,soft,w,True)
            b=self.native.evaluate(5,pts,zz,*full,True)
            np.testing.assert_allclose(a,b,rtol=1e-9,atol=1e-12)
            state=model.state(25.,xyz.reshape(-1,3),q.ravel(),'planar_mg')
            field,f,profile,boundary,induced,beam=state
            self.assertLess(boundary,1e-10)
            # Full matrix equation combines patch and induced conductor charge
            # with direct beam potential to recover the prescribed boundary.
            d=model.direct(model.s.r,model.s.z,beam)[:,:,0].T
            np.testing.assert_allclose(
                (model.m.mat[:model.mm+1]@(model.patch-induced)[...,None])[...,0]+d,
                model.delta,atol=1e-10)
            plane=np.array([[0.,0.,5.],[2.,3.,5.]])
            np.testing.assert_allclose(field.drop(plane),25.,atol=1e-11)
            zero,f0,profile0,_,_,_=model.state(25.,xyz.reshape(-1,3),q.ravel()*0,'energy_resolved')
            empty=model.make_field(25.)
            points=np.array([[.3,.2,.4],[1.,.4,1.5],[3.,1.,4.]])
            np.testing.assert_allclose(zero.drop(points),empty.drop(points),atol=1e-11)
            np.testing.assert_allclose(f0,model.pfield,atol=1e-12)
            np.testing.assert_allclose(profile0,model.pprofile,atol=1e-12)
            # Negative electron charge screens the cathode normal field at
            # least at some surface positions; no incorrect sign convention.
            self.assertGreater(np.max(model.pfield-f),0.)

    def test_archived_stationary_results(self):
        path=ROOT/'experiments/ev07g'
        def rows(name):
            with (path/name).open() as f:return list(csv.DictReader(f))
        data=rows('scan.csv');self.assertEqual(len(data),48)
        axis=[r for r in data if r['case'] in ('uniform','ring') and r['method']=='moving']
        self.assertEqual(len(axis),12)
        for r in axis:
            self.assertEqual(r['old_axis_status'],'ok')
            self.assertLess(abs(float(r['old_axis_rel_error'])),1e-4)
        for r in data:
            self.assertEqual(r['status'],'ok')
            tol=float(r['tolerance'])
            for k in ('charge_residual','current_residual','flight_residual'):
                self.assertLess(float(r[k]),tol)
            self.assertLess(float(r['position_residual_nm']),.01*float(r['soft_nm'])*tol/2e-4)
            self.assertLess(float(r['boundary_residual_v']),1e-10)
            self.assertLess(float(r['anode_residual_v']),1e-10)
            self.assertLess(float(r['flux_balance']),1e-12)
            self.assertLess(float(r['uncovered_fraction']),.005)
            if r['method']=='moving':
                self.assertLess(float(r['energy_error_v'])/float(r['vacuum_v']),5e-5)
                if r['case'] in ('uniform','ring','pair'):
                    self.assertLess(np.hypot(float(r['centroid_x_nm']),float(r['centroid_y_nm'])),1e-6)
        for name,control,value in [('m10.csv','modes','10'),('g6.csv','groups','6'),
                                   ('physical-normal.csv','physical_normal','True')]:
            control_rows=rows(name)
            self.assertEqual(len(control_rows),2)
            for r in control_rows:
                self.assertEqual(r['status'],'ok')
                self.assertEqual(r[control],value)
                self.assertLess(float(r['charge_residual']),float(r['tolerance']))
                self.assertLess(float(r['current_residual']),float(r['tolerance']))
        # Independent charge sum over archived Gauss time nodes.
        source=rows('sources.csv');self.assertEqual(len(source),8*4*12*12)
        points=rows('impacts.csv');self.assertEqual(len(points),8*4*12)
        for r in data:
            if r['method']!='moving' or r['law']!='energy_resolved':continue
            ss=[x for x in source if x['gap_nm']==r['gap_nm'] and x['case']==r['case']]
            pp=[x for x in points if x['gap_nm']==r['gap_nm'] and x['case']==r['case']]
            charge=sum(float(x['electrons']) for x in ss)
            collected=sum(float(x['flux_na']) for x in pp)
            self.assertAlmostEqual(charge/float(r['charge_electrons']),1.,places=8)
            self.assertAlmostEqual(collected/float(r['poisson_na']),1-float(r['uncovered_fraction']),places=8)

if __name__=='__main__':unittest.main()
