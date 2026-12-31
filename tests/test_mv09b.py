"""Fixed-field-solver policy, held-out checks and regression tests."""
import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import read, LAWS
from mv09b import (ARCHIVE, CURVED, NEW, REFERENCE, Point, choose, solve,
                   select_law)
from mv09b_benchmark import POINTS, schedule
from mv09b_probe import sample_grid
from mv09b_report import PRIOR, audit, decisions, live, replay, timings


class EmissionChoice(unittest.TestCase):
    def test_strict_and_loose(self):
        self.assertEqual(choose(.03,.05),(REFERENCE,'strict_tolerance'))
        self.assertEqual(choose(.097,.10),(CURVED,'within_limit'))
        self.assertEqual(choose(.099,.10),(REFERENCE,'margin'))
        self.assertEqual(choose(.101,.10),(REFERENCE,'over_limit'))
        self.assertEqual(choose(.16,.25),(REFERENCE,'over_limit'))

    def test_invalid_budget_or_probe(self):
        for t in (0,-1,math.inf,math.nan):
            with self.assertRaises(ValueError):
                solve(POINTS[0],tolerance=t)
        for x in (-.1,None,math.inf,math.nan):
            self.assertEqual(choose(x,.10),(REFERENCE,'invalid_probe'))

    def test_solver_must_remain_fixed(self):
        with self.assertRaises(ValueError):
            solve(POINTS[0],solver='auto')

    def test_forced_or_strict_skips_probe(self):
        with patch('mv09b.probe',side_effect=AssertionError('unexpected probe')):
            for law in LAWS:
                self.assertEqual(select_law(None,POINTS[0],law,.1),(law,'forced',None))
            self.assertEqual(select_law(None,POINTS[0],'auto',.05)[0],REFERENCE)

    def test_unlisted_and_unsupported(self):
        unlisted=Point(4.5,23.,'W',8.)
        self.assertEqual(select_law(None,unlisted,'auto',.15),(REFERENCE,'unvalidated_case',None))
        with patch('mv09b.CurrentPair') as constructor:
            r=solve(Point(7.,20.,'Mo',8.))
            constructor.assert_not_called()
            self.assertEqual(r['status'],'unsupported')
            self.assertIsNone(r['current_na'])

    def test_fallback_restarts_same_solver(self):
        with patch('mv09b.CurrentPair') as pair, \
             patch('mv09b.select_law',return_value=(CURVED,'within_limit',.08)), \
             patch('mv09b.evaluate',side_effect=[dict(status='unconverged',detail='failed'),
                                                dict(status='ok',current_na=15.)]) as calc:
            r=solve(NEW[0],'poisson','auto',.10)
            self.assertEqual(pair.call_count,2)
            self.assertEqual([x.args[2:] for x in calc.call_args_list],
                             [(CURVED,'poisson'),(REFERENCE,'poisson')])
            self.assertEqual((r['selected'],r['current_na']),(REFERENCE,15.))

    def test_failed_reference_has_no_substitute(self):
        with patch('mv09b.CurrentPair'),patch('mv09b.evaluate',return_value=dict(
                status='unconverged',detail='test',current_na=None)) as calc:
            r=solve(POINTS[0])
            self.assertEqual(calc.call_count,1)
            self.assertEqual(r['status'],'unconverged')
            self.assertIsNone(r['current_na'])


class EmissionArchive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.old=read(PRIOR/'runs.csv')
        cls.probes=read(ARCHIVE/'probes.csv')
        cls.rows=read(ARCHIVE/'runs.csv')

    def test_live_first_ring(self):
        self.assertAlmostEqual(next(sample_grid())['estimate'],float(self.probes[0]['estimate']),places=8)

    def test_archived_candidates(self):
        data=list(replay(self.old,self.probes))
        self.assertEqual(len(data),58)
        for r in data:
            self.assertGreater(abs(r['fn_error']),.15)
            self.assertGreater(r['planar_mg_error'],.15)
            self.assertGreater(r['curved_mg_error'],.05)
            self.assertLess(r['curved_mg_error'],.15)
        d=list(decisions(data))
        self.assertFalse(any(r['false_accept'] for r in d))
        self.assertEqual(sum(r['selected']==CURVED and r['tolerance']==.10 for r in d),16)

    def test_archive_mismatch(self):
        with self.assertRaises(ValueError):
            list(replay(self.old,self.probes[:-1]))
        with self.assertRaises(ValueError):
            list(replay(self.old,[{**self.probes[0],'phi_ev':1.}]+self.probes[1:]))

    def test_new_inputs_and_repeats(self):
        self.assertEqual(len(list(schedule())),96)
        self.assertEqual(len(list(timings(self.rows))),12)
        for p in NEW:
            self.assertFalse(any((float(r['radius_nm']),float(r['gap_nm']),r['metal'],
                float(r['nominal_first_ring_v_nm']))==(p.radius_nm,p.gap_nm,p.metal,p.field_v_nm)
                for r in self.old))
        data=list(live(self.rows,self.old))
        self.assertEqual(len(data),8)
        self.assertFalse(any(r['false_accept'] for r in decisions(data)))

    def test_corrupt_measurements(self):
        for key,value in [('solver','poisson'),('elapsed_s',-1),('selected',REFERENCE)]:
            with self.assertRaises(ValueError):
                audit([{**self.rows[0],key:value}]+self.rows[1:])
        with self.assertRaises(ValueError):
            audit(self.rows[:-1])


if __name__=='__main__':
    unittest.main()
