"""Physics and regression checks for moving-space-charge transport."""
import csv
import sys
import unittest
from pathlib import Path

import numpy as np
from scipy.constants import elementary_charge

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'viz'))
from ev06_planar import ACCEL
from ev06_tip import NA_FS_TO_ELECTRONS,Model,ring_kernel,surface_influence
from ev06d_transport import ring_terms,RingField,retrace,MovingModel


class Planar:
    def __init__(self,v,gap,power):
        self.v=v;self.gap=gap;self.power=power

    def drop(self,r,z):
        return self.v*(np.asarray(z)/self.gap)**self.power

    def gradient(self,r,z):
        z=np.asarray(z)
        return np.column_stack((np.zeros_like(z),self.v*self.power/self.gap*(z/self.gap)**(self.power-1)))


class TestEV06D(unittest.TestCase):
    def test_ring_derivatives(self):
        r=np.array([0.,1e-8,.01,-.3,1.,2.,3.])
        z=np.array([.3,.4,1.,1.,.8,-1.,2.])
        sr=np.array([.8,2.1,3.]);sz=np.array([.15,-.5,2.])
        soft=np.array([.12,.01,.1])
        _,gr,gz=ring_terms(r,z,sr,sz,soft,True)
        h=1e-5
        for a,dx,dz in ((gr,h,0),(gz,0,h)):
            fd=(ring_terms(r+dx,z+dz,sr,sz,soft)-ring_terms(r-dx,z-dz,sr,sz,soft))/(2*h)
            np.testing.assert_allclose(a,fd,rtol=2e-6,atol=2e-8)

    def test_ring_anode_boundary(self):
        field=RingField(5.,30.,[1.,2.],[0.,1.],[0.,.1],[2.,.3])
        r=np.linspace(0,5,21);z=np.full_like(r,5.)
        np.testing.assert_allclose(field.drop(r,z),30.,atol=1e-13)
        np.testing.assert_allclose(field.gradient(r,z)[:,0],0.,atol=1e-13)

    def test_planar_laplace_and_child_langmuir_flight(self):
        v,gap=20.,10.
        starts=np.array([[.2,.16],[.7,.3]])
        normals=np.tile([0.,1.],(2,1))
        for power in (1.,4/3):
            f=Planar(v,gap,power)
            # Integrate dz/sqrt(2ACCEL*V(z)), independent of ODE solver.
            alpha=1-power/2
            exact=gap/np.sqrt(2*ACCEL*v)*(1-(starts[:,1]/gap)**alpha)/alpha
            p=retrace(f,starts,normals,exact*.95,24,rtol=1e-8)
            np.testing.assert_allclose(p.flight,exact,rtol=2e-7)
            np.testing.assert_allclose(p.r.reshape(2,-1),np.broadcast_to(starts[:,0,None],(2,24)),atol=1e-12)
            np.testing.assert_allclose(p.dt.reshape(2,-1).sum(axis=1),exact,rtol=2e-7)
            self.assertLess(p.energy_error,1e-5)
            self.assertTrue(np.all(p.z<gap))
            # Current times residence time, independent transport-flux identity.
            i=np.array([7.,13.])
            q=NA_FS_TO_ELECTRONS*np.repeat(i,24)*p.dt
            self.assertAlmostEqual(q.sum()/(i@exact*1e-24/elementary_charge),1.,places=6)

    def test_zero_charge_and_bem_perturbation(self):
        m=MovingModel(5,n=24,groups=6,segments=12,launch=.2,soft=.15)
        p=m.paths;v=25.;q=np.zeros_like(p.r)
        _,coeff,f,boundary=m.electrostatics(v,p.r,p.z,q)
        rr=np.array([0.,1.,3.,5.]);zz=np.array([.4,.8,2.,4.])
        np.testing.assert_allclose(f.drop(rr,zz),v*m.s.drop(rr,zz),atol=1e-11)
        np.testing.assert_allclose(coeff,v*m.s.field,atol=1e-11)
        self.assertLess(boundary,1e-12)
        q[:]=.005
        sigma,coeff,f,boundary=m.electrostatics(v,p.r,p.z,q)
        self.assertGreater(sigma[0],0)
        self.assertLess(boundary,1e-12)
        reference=(v*m.s.drop(rr,zz)+surface_influence(rr,zz,m.rn,m.zn,5)@sigma
                   -ring_kernel(rr,zz,p.r,p.z,5,m.soft)@q)
        np.testing.assert_allclose(f.drop(rr,zz),reference,atol=1e-11)
        np.testing.assert_allclose(f.drop(rr,np.full_like(rr,5)),v,atol=1e-12)

    def test_retraced_fixed_point_and_independent_seed(self):
        m=MovingModel(5,n=24,groups=6,segments=12,launch=.2,soft=.15)
        cold=m.solve('planar_mg',25.)
        fixed=Model(5,n=24,groups=6,segments=12,launch=.2,soft=.15).solve('planar_mg',25.)
        warm=m.solve('planar_mg',25.,initial_current=fixed['poisson_na'])
        self.assertEqual(cold['status'],'ok')
        self.assertEqual(warm['status'],'ok')
        self.assertEqual(fixed['status'],'ok')
        self.assertLess(abs(warm['poisson_na']/cold['poisson_na']-1),3e-4)
        self.assertLess(abs(warm['poisson_na']/fixed['poisson_na']-1),.01)
        self.assertGreater(warm['max_path_shift_nm'],1e-3)
        self.assertLess(warm['position_residual_nm'],.01*m.soft)
        for key in ('charge_residual','current_residual','flight_residual'):
            self.assertLess(warm[key],2e-4)
        self.assertLess(warm['boundary_residual_v'],1e-10)
        self.assertLess(warm['energy_error_v']/warm['vacuum_v'],5e-5)
        self.assertLess(warm['flux_balance'],1e-12)


    def test_reference_comparison_rows(self):
        root=Path(__file__).resolve().parents[1]
        with (root/'experiments/ev06d/nanogap.csv').open() as f:
            rows=list(csv.DictReader(f))
        with (root/'experiments/ev06/nanogap.csv').open() as f:
            old={(r['gap_nm'],r['mesh'],r['target_na'],r['law']):r for r in csv.DictReader(f)}
        self.assertEqual(len(rows),24)
        self.assertEqual({int(r['gap_nm']) for r in rows},{5,10,15,20,25,30,50,80})
        self.assertEqual({r['law'] for r in rows},{'planar_mg','curved_mg','energy_resolved'})
        for row in rows:
            before=old[row['gap_nm'],row['mesh'],row['target_na'],row['law']]
            self.assertEqual(row['target_na'],'10')
            self.assertEqual(row['status'],'ok')
            self.assertEqual(float(row['laplace_circuit_na']),float(before['laplace_circuit_na']))
            self.assertEqual(float(row['fixed_path_na']),float(before['poisson_na']))
            self.assertAlmostEqual(float(row['poisson_na'])/float(row['fixed_path_na']),
                                   float(row['ratio_moving_to_fixed']),places=8)
            for key in ('charge_residual','current_residual','flight_residual'):
                self.assertLess(float(row[key]),2e-4)
            self.assertLess(float(row['position_residual_nm']),.01*float(row['soft_nm']))
            self.assertLess(float(row['energy_error_v'])/float(row['vacuum_v']),5e-5)


if __name__=='__main__':
    unittest.main()
