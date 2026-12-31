"""Contract tests for the fixed-emission-law solver selector."""
from dataclasses import replace
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev04_barrier import BarrierDomain
from mv08b import read
from mv09a import ARCHIVE, Case, CurrentPair, EXTENSION, LIMIT, MARGIN, gate, solve
from mv09a_benchmark import cases, schedule
from mv09a_report import PRIOR, audit, replay, timing


def probe(excess):
    return dict(probe_status='ok',probe_laplace_na=100.,probe_current_na=100./(1+excess))


class SelectionTest(unittest.TestCase):
    case=Case(4.,20.,'W_Li',8.,'curved_mg')

    def test_gate_reserve_and_cap(self):
        for x,tol,expected in [(.048,.05,'within_limit'),(.0495,.05,'margin'),
                               (.051,.05,'over_limit'),(.015,.01,'over_limit'),
                               (.051,.1,'over_limit'),(-.01,.05,'unexpected_response')]:
            self.assertEqual(gate(probe(x),tol)[0],expected)
        for t in (0,-1,float('nan'),float('inf')):
            with self.assertRaises(ValueError):
                solve(self.case,tolerance=t)

    def test_bad_probe_cannot_accept(self):
        for bad in (0,None,-2,float('nan'),float('inf')):
            self.assertEqual(gate(dict(probe(.01),probe_current_na=bad),LIMIT)[0],'probe_failed')
        self.assertEqual(gate({},LIMIT)[0],'probe_failed')

    def test_unsupported_skips_model(self):
        with patch('mv09a.CurrentPair') as constructor:
            for c in (replace(self.case,metal='other'),replace(self.case,law='other'),
                      replace(self.case,gap_nm=45),replace(self.case,field_v_nm=12)):
                out=solve(c)
                self.assertEqual(out['status'],'unsupported')
                self.assertIsNone(out['current_na'])
            constructor.assert_not_called()

    def fixture(self):
        m=object.__new__(CurrentPair)
        m.s=type('Surface',(),{'field':[.25]})()
        m.phi=4.5
        return m

    def test_fast_branch_returns_vacuum_without_closure(self):
        m=self.fixture()
        with patch.object(m,'first_update',return_value=probe(.02)), \
             patch.object(m,'closed',side_effect=AssertionError('unexpected closure')):
            result={}
            m.route(self.case,'auto',LIMIT,result)
            self.assertEqual(result['selected'],'laplace')
            self.assertEqual(result['current_na'],100.)

    def test_failed_probe_uses_full_solve(self):
        m=self.fixture()
        with patch.object(m,'first_update',side_effect=BarrierDomain('domain')), \
             patch.object(m,'vacuum',return_value=100.), \
             patch.object(m,'closed',return_value=dict(status='ok',current_na=91.)) as closed:
            r={}
            m.route(self.case,'auto',LIMIT,r)
            self.assertEqual(r['selected'],'poisson')
            self.assertEqual(r['reason'],'probe_failed')
            closed.assert_called_once()

    def test_forced_modes_and_outside_grid_skip_probe(self):
        m=self.fixture()
        with patch.object(m,'first_update',side_effect=AssertionError('unexpected probe')), \
             patch.object(m,'vacuum',return_value=100.), \
             patch.object(m,'closed',return_value=dict(status='ok',current_na=90.)):
            for mode,c,tol,reason,expected in [
                    ('auto',replace(self.case,radius_nm=4.5),LIMIT,'unvalidated_case',90.),
                    ('auto',self.case,MARGIN,'tight_tolerance',90.),
                    ('poisson',self.case,LIMIT,'forced',90.),
                    ('laplace',self.case,LIMIT,'forced',100.)]:
                r={}
                m.route(c,mode,tol,r)
                self.assertEqual((r['reason'],r['current_na']),(reason,expected))

    def test_failed_closure_never_substitutes_laplace(self):
        with patch('mv09a.CurrentPair',return_value=self.fixture()), \
             patch.object(CurrentPair,'first_update',return_value=probe(.10)), \
             patch.object(CurrentPair,'solve',return_value=dict(status='unconverged',iterations=45)):
            r=solve(self.case)
            self.assertEqual((r['selected'],r['status']),('poisson','unconverged'))
            self.assertIsNone(r['current_na'])

    def test_timing_design(self):
        self.assertEqual(len(list(cases())),12)
        self.assertEqual(len(list(schedule())),108)
        self.assertTrue(all(c.eligible() for c in EXTENSION))
        for i in range(12):
            for m in ('laplace','poisson','auto'):
                self.assertEqual({s for _,j,_,_,s,mode in schedule() if j==i and mode==m},{0,1,2})

    def test_measured_branches_match(self):
        r=list(timing(read(ARCHIVE/'runs.csv'),read(PRIOR/'runs.csv')))
        self.assertEqual(len(r),12)
        self.assertTrue(all(abs(x['selected_error'])<=LIMIT for x in r))
        self.assertEqual({x['selected'] for x in r},{'laplace','poisson'})

    def test_malformed_timings(self):
        rows=read(ARCHIVE/'runs.csv')
        for k,value in [('elapsed_s',-1),('case_id',8),('probe_s',.1),('reason','changed')]:
            with self.subTest(key=k),self.assertRaises(ValueError):
                audit([{**rows[0],k:value}]+rows[1:])
        with self.assertRaises(ValueError):
            audit(rows[:-1])

    def test_archive_replay(self):
        for tol,n in [(.01,52),(.02,58),(.05,75)]:
            data=list(replay(read(PRIOR/'runs.csv'),tol))
            self.assertEqual(len(data),112)
            self.assertEqual(sum(r['selected']=='laplace' for r in data),n)
            self.assertTrue(all(abs(r['selected_error'])<=tol for r in data))


if __name__=='__main__':
    unittest.main()
