"""Interval screening, evidence checks and switching regression."""
import math
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import read
from mv09e_sweep import ARCHIVE, CASES, GRID, CENTERS
from mv09e_policy import ORDER, REF, Limits, METRICS, decide, screen
from mv09e_report import evaluate, timing, label


class PolicyTest(unittest.TestCase):
    def setUp(self):
        self.checks={(key,j):dict.fromkeys(METRICS,0.) for key in ORDER for j in CENTERS}
        self.limits=Limits(.05)

    def test_prefers_one_branch(self):
        self.assertEqual(decide(self.checks,self.limits),(ORDER[0],ORDER[0],'qualified'))
        self.checks[ORDER[0],0]['i']=.06
        self.assertEqual(decide(self.checks,self.limits)[1],ORDER[1])

    def test_one_failed_check_rejects_entire_proposal(self):
        for metric in METRICS:
            with self.subTest(metric=metric):
                self.checks[ORDER[0],1]=dict.fromkeys(METRICS,0.)
                self.checks[ORDER[0],1][metric]=.2
                self.assertEqual(decide(self.checks,self.limits),
                                 (ORDER[0],REF,'verification_failed_'+metric))

    def test_unresolved_reference(self):
        self.checks[REF,-1]['rms']=.021
        self.assertEqual(decide(self.checks,self.limits),(None,None,'unresolved_reference'))

    def test_invalid_budget(self):
        for x in (0,-1,math.inf,math.nan):
            for k in METRICS:
                with self.assertRaises(ValueError):
                    Limits(**{'i':.05,k:x})

    def test_bad_evidence(self):
        self.checks[REF,0]['i']=math.nan
        with self.assertRaises(ValueError):
            decide(self.checks,self.limits)
        del self.checks[REF,0]
        with self.assertRaises(ValueError):
            decide(self.checks,self.limits)

    def test_opposite_signs_do_not_cancel(self):
        values={}
        for level in ('standard','fine'):
            for key in ORDER:
                values[level,key,0]=dict(i=80. if key==ORDER[2] else 100.,
                                          g=1.,rms=1.,step_change=0.)
        scores=screen(values,ORDER[0],0)
        self.assertAlmostEqual(scores['i'],.2+.25+.2*.25)
        values['fine',REF,0]['g']=1.01
        self.assertAlmostEqual(screen(values,REF,0)['g_reserve'],.01)


class ArchiveTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw=read(ARCHIVE/'stencils.csv')
        cls.auto=read(ARCHIVE/'automatic.csv')
        cls.live=read(ARCHIVE/'replay.csv')
        cls.scores,cls.curves,cls.summary=evaluate(cls.raw,cls.auto)

    def test_one_pair_per_interval(self):
        self.assertEqual(len(self.raw),216)
        self.assertEqual(len(self.curves),60)
        self.assertEqual(len(self.scores),120)
        for record in self.summary:
            n=record['study']
            rows=[r for r in self.curves if r['study']==n and r['policy']=='interval']
            self.assertEqual({r['branch'] for r in rows},{record['selected']})
            self.assertEqual({r['step'] for r in rows},set(CENTERS))
            self.assertFalse(any(r['switch'] for r in rows))
            for metric in METRICS:
                self.assertLessEqual(record['interval_max_'+metric],record[metric+'_limit'])

    def test_switching_regression(self):
        pt=next(r for r in self.summary if r['study']=='Pt_edge')
        self.assertEqual(pt['pointwise_negative'],2)
        self.assertEqual(pt['interval_negative'],0)
        self.assertTrue(any(r['selected']==label(REF) for r in self.summary))
        self.assertTrue(any(r['selected']!=label(REF) for r in self.summary))

    def test_replay_is_forced(self):
        self.assertEqual(len(self.live),len(CASES)*len(GRID))
        timing(self.raw,self.live,[dict(r) for r in self.summary])
        bad=[dict(r) for r in self.live]
        bad[0]['solver']='auto'
        with self.assertRaises(ValueError):
            timing(self.raw,bad,[dict(r) for r in self.summary])

    def test_corrupt_voltage_or_controls(self):
        for k in ('voltage_v','mesh','phi_ev','charge_residual','laplace_spot_rms_nm'):
            with self.subTest(k=k),self.assertRaises(ValueError):
                evaluate([{**self.raw[0],k:'nan'}]+self.raw[1:],self.auto)

    def test_no_silent_omissions(self):
        with self.assertRaises(ValueError):
            evaluate(self.raw[:-1],self.auto)
        with self.assertRaises(ValueError):
            evaluate(self.raw,self.auto[:-1])

    def test_tight_limits_leave_no_qualified_result(self):
        _,curves,summary=evaluate(self.raw,self.auto,Limits(1e-10))
        self.assertTrue(all(r['reason']=='unresolved_reference' for r in summary))
        self.assertTrue(all(r['policy']=='pointwise' for r in curves))
