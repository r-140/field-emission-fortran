"""Numerical safeguards for MV-08B.2."""
import csv
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev06d_native import NativeRing, build
from mv08b2 import LAWS, gauss_flux, jobs_for, build_fast
from mv08b2_crossings import refine
from mv08b2_report import audit_crossings, check_pair, transitions

ARCHIVE=ROOT/'experiments/mv08b2'


def read(name):
    with (ARCHIVE/name).open() as f:
        return list(csv.DictReader(f))


class Quadrature(unittest.TestCase):
    def test_exact_moments_and_positive_weights(self):
        x=(np.arange(32)+.5)/32
        for q in (np.ones_like(x),x*np.exp(-30*x*x),np.exp(-200*x)):
            for n in (4,6,8):
                t,w,res=gauss_flux(x,q,n)
                self.assertTrue(np.all(w>0) and np.all(np.diff(t)>0))
                self.assertLess(res,1e-12)
                for k in range(2*n):
                    self.assertLess(abs(w@t**k-q@x**k)/q.sum(),1e-12)

    def test_bad_flux_fails(self):
        for q in ([0.,0.],[-1.,2.],[1.,np.nan],[1.,0.]):
            with self.assertRaises(ValueError):
                gauss_flux([.1,.9],q,2)

    def test_moving_current_updates_nodes(self):
        x=np.linspace(0,1,16)
        a=gauss_flux(x,np.exp(-10*x),4)[0]
        b=gauss_flux(x,np.exp(10*x),4)[0]
        self.assertTrue(np.all(b>a))

    def test_recover_all_nodes(self):
        x=np.linspace(.1,.9,8)
        q=np.linspace(1.,2.,8)
        t,w,_=gauss_flux(x,q,len(q))
        np.testing.assert_allclose(t,x,atol=1.e-13)
        np.testing.assert_allclose(w,q,atol=1.e-13)


class SolverChecks(unittest.TestCase):
    @unittest.skipUnless(shutil.which('cc'),'C compiler unavailable')
    def test_simd_vs_scalar_including_axis_near_ring_and_image(self):
        rng=np.random.default_rng(20261230)
        with tempfile.TemporaryDirectory() as d:
            old=NativeRing(build(Path(d)/'scalar.so'))
            fast=NativeRing(build_fast(Path(d)))
            sr=rng.uniform(.02,5.,259)
            sz=rng.uniform(-4.,4.,259)
            soft=rng.uniform(.001,.12,259)
            w=rng.uniform(0.,.01,259)
            r=np.r_[0.,1e-9,1e-4,-.01,-2.,sr[:5],rng.uniform(.01,5.,100)]
            z=np.r_[1.,1.,.1,5.,5.,sz[:5],rng.uniform(-1.,5.,100)]
            for grad in (True,False):
                args=5.,20.,r,z,sr,sz,soft,w,grad
                a,b=old.evaluate(*args),fast.evaluate(*args)
                for x,y in (zip(a,b) if grad else [(a,b)]):
                    np.testing.assert_allclose(x,y,atol=3e-11,rtol=3e-11)

    def test_voltage_and_mesh_matching(self):
        a=read('optics/runs.csv')[0]
        for k in ('voltage_v','mesh','vacuum_v','groups'):
            with self.assertRaises(ValueError):
                check_pair(a,dict(a,**{k:'0'}))

    def test_crossing_requires_resolved_bracket(self):
        res=refine(lambda v:v/100,4.,7.)
        self.assertEqual(res['status'],'bracket_verified')
        self.assertAlmostEqual(res['voltage_v'],5.)
        self.assertEqual(refine(lambda v:.03,4.,7.)['status'],'no_bracket')
        with self.assertRaises(ValueError):
            refine(lambda v:np.nan,4.,7.)

    def test_high_controls_preserved(self):
        jobs=jobs_for('high')
        self.assertEqual(len(jobs),4)
        for j in jobs:
            self.assertEqual(j['method'],'legacy')
            self.assertEqual(j['controls']['mesh'],64)
            self.assertEqual(j['controls']['groups'],12)
            self.assertEqual(j['controls']['segments'],16)
            self.assertAlmostEqual(j['voltage_v'],79.28545186)

    def test_archived_crossings_use_raw_paired_currents(self):
        rows,verified=audit_crossings(ARCHIVE/'threshold-extended')
        self.assertEqual(len(rows),6)
        self.assertEqual(len(verified),6)
        self.assertLess(max(abs(r['relative_to_base']) for r in verified),.001)

    def test_high_repeats_match_interrupted_controls(self):
        rows=read('high/runs.csv')
        original=read('../mv08b/high/runs.csv')
        self.assertEqual({r['law'] for r in rows},set(LAWS))
        for r in rows:
            prior,=[b for b in original if b['law']==r['law'] and b['mesh']=='64']
            check_pair(r,prior)
            self.assertEqual((r['method'],r['status']),('legacy','ok'))

    def test_archived_flux_and_rms(self):
        rows=read('optics/runs.csv')
        for r in rows:
            w=np.array(json.loads(r['poisson_group_flux_profile']))
            radius=np.array(json.loads(r['poisson_impact_profile']))
            self.assertEqual(len(w),int(r['groups']))
            self.assertTrue(np.all(w>0))
            self.assertAlmostEqual(w.sum()/float(r['poisson_collected_na']),1.,places=9)
            rms=np.sqrt(np.average(radius**2,weights=w))
            self.assertAlmostEqual(rms/float(r['poisson_spot_rms_nm']),1.,places=9)
            self.assertLess(float(r['max_moment_residual']),1e-10)
        for ref in read('all-rings/runs.csv'):
            a,=[r for r in rows if r['law']=='energy_resolved' and r['mesh']=='32'
                and r['groups']=='6' and r['gap_nm']==ref['gap_nm']]
            check_pair(a,ref,('groups',))
            for metric in ('poisson_spot_rms_nm','poisson_current_na'):
                self.assertLess(abs(float(a[metric])/float(ref[metric])-1),1e-4)

    def test_every_transition_is_accounted_for(self):
        a=read('optics/runs.csv')
        self.assertEqual(len(a),40)
        self.assertEqual(len(transitions(a)),2*len(LAWS)*2*2*5)
        a[0]['poisson_status']='unresolved'
        self.assertTrue(any(r['status']=='missing' for r in transitions(a)))
        with self.assertRaises(ValueError):
            transitions(a+a[:1])


if __name__=='__main__':unittest.main()
