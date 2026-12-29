"""Positive moment quadrature, vacuum monitor and archived stationary checks."""
import csv
import json
from pathlib import Path
import sys
import unittest
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
sys.path.insert(0,str(ROOT/'scripts'))
import ev07k as k
from ev07j import verify
from ev07h import read_rows
from ev07i import moment
from ev07g import NA_FS_TO_ELECTRONS
from test_ev07i import mock_cap
from mv_audit import audit

class TestEV07K(unittest.TestCase):
    def test_gauss_positive_exact(self):
        rng=np.random.default_rng(42)
        for n in (1,2,3,17,32):
            for _ in range(10):
                s=np.sort(rng.uniform(0,12,n));q=rng.lognormal(0,5,n)
                node,w=k.two_nodes(s,q)
                self.assertTrue(np.all(w>=0))
                self.assertGreaterEqual(node[0],s.min()-1e-12)
                self.assertLessEqual(node[1],s.max()+1e-12)
                for power in range(4):
                    self.assertAlmostEqual(w@(node/12)**power/q.sum(),q@(s/12)**power/q.sum(),places=12)
        node,w=k.two_nodes([2,4,8],[0,0,0]);np.testing.assert_equal(w,0)
        node,w=k.two_nodes([2,4,8],[0,7,0]);np.testing.assert_allclose(node,4)
        np.testing.assert_allclose(w,[3.5,3.5])
        with self.assertRaises(ValueError):k.two_nodes([1,2],[1,-1])

    def test_per_block_and_symmetry(self):
        m=mock_cap();s=(np.arange(m.n)+.5)/m.n
        a=np.arange(m.k)*2*np.pi/m.k
        current=np.zeros((4*m.n,m.k));current[:m.n]=np.exp(-5*s[:,None])*(1+.6*np.cos(2*a))
        phi=np.full_like(current,k.MEAN);phi[:m.n]-=.1*np.cos(2*a)[None,:]*s[:,None]
        for g in (4,6,8,12):
            q=k.MomentQuadrature(m,phi,current,g,12,'pair')
            z=q.nodes(current)
            np.testing.assert_allclose(q.flux(current),z.flux)
            self.assertEqual(len(z.flux),g*12)
            self.assertAlmostEqual(z.flux.sum(),current[:m.n].sum(),places=12)
            for d in range(4):
                self.assertAlmostEqual(z.flux@(z.s/q.arc[-1])**d,
                    current[:m.n].sum(axis=1)@(q.sc/q.arc[-1])**d,places=11)
            self.assertLess(q.moment_errors.max(),1e-12)
            np.testing.assert_allclose(np.linalg.norm(z.starts-z.surface,axis=1),k.LAUNCH,atol=1e-12)
            self.assertAlmostEqual(z.flux@z.surface[:,0],0,places=10)

    def test_leverage_monitor(self):
        q=np.ones((32,12));xy=np.zeros((32,12,2));a=np.arange(12)*2*np.pi/12
        xy[:,:,0]=np.linspace(1,10,32)[:,None]*np.cos(a)
        xy[:,:,1]=np.linspace(1,10,32)[:,None]*np.sin(a)
        e=k.leverage_partitions(q,xy,4)
        self.assertEqual((e[0],e[-1]),(0,32));self.assertTrue(np.all(np.diff(e)>0))
        self.assertLess(e[-1]-e[-2],e[1]-e[0])
        np.testing.assert_array_equal(k.leverage_partitions(q,xy+17,4),e)

    def test_mv_audit(self):
        r=audit(ROOT/'experiments/ev06/planar.csv')
        self.assertEqual(sum(x['matched_samples'] for x in r),4276)
        for x in r:
            self.assertLess(x['max_log_ratio'],0)
            self.assertEqual(x['pass_20pct'],0)
            self.assertAlmostEqual(x['log_ratio'],x['log_barrier_term']+x['log_vacuum_term'])
            self.assertAlmostEqual(x['log_ratio'],x['log_vacuum_fn_term']+x['log_barrier_poisson_term'])
        archived=read_rows(ROOT/'experiments/mv-audit/planar-screen.csv')
        self.assertEqual(len(archived),len(r))
        for a,b in zip(r,archived):self.assertAlmostEqual(a['min_relative_error'],float(b['min_relative_error']))

    def test_pilot_plan_subset(self):
        self.assertEqual(len(k.plan('pilot')),7)
        self.assertTrue(set(k.plan('pilot'))<=set(k.plan('full')))
        self.assertEqual(len(k.plan('full')),96)

    def test_archived_stationary(self):
        for folder in (ROOT/'experiments/ev07k',ROOT/'experiments/ev07k/refinement'):
            report=json.loads((folder/'summary.json').read_text())
            rows={r['run_key']:dict(row=r,points=[],history=[]) for r in read_rows(folder/'raw.csv')}
            for filename,field in [('impacts.csv','points'),('history.csv','history')]:
                for r in read_rows(folder/filename):rows[r['run_key']][field].append(r)
            new=[r for r in rows.values() if r['row']['quadrature'] in k.METHODS]
            self.assertEqual(len(new),report['attempted_new'])
            self.assertEqual(sum(verify(r['row'],r['points'],r['history']) for r in new),report['valid_new'])
            for item in new:
                r=item['row'];points=item['points']
                if not verify(r,points,item['history']):continue
                for d in range(4):self.assertLess(float(r[f'moment_residual_{d}']),1e-10)
                charge=sum(float(p['flux_na'])*float(p['flight_fs']) for p in points)*NA_FS_TO_ELECTRONS
                self.assertAlmostEqual(charge/float(r['charge_electrons']),1,places=10)
                for d in (1,2):
                    self.assertAlmostEqual(moment([float(p['flux_na']) for p in points],
                                                 [float(p['angle_rad']) for p in points],d),float(r[f'flux_m{d}']),places=12)

if __name__=='__main__':unittest.main()
