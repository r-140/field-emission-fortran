"""Sparse support, reserved numerical margins, holdout and cost regression."""
import math
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import read
from mv09b import REFERENCE
from mv09e_policy import REF, ORDER, METRICS, Limits
from mv09e_report import label
from mv09e_sweep import ARCHIVE as PRIOR, GRID
from mv09f_sweep import ARCHIVE, CASES, DENSE, MIDPOINTS, PLANS, support
from mv09f_policy import choose, prepare, qualify, recover
from mv09f_report import analyze, aggregate, evidence, timings, G_LIMITS


class SamplingTest(unittest.TestCase):
    def test_support_is_not_the_number_of_centers(self):
        self.assertEqual(support(PLANS['high']),(0,1,2,3,4))
        self.assertEqual(len(support(PLANS['center_high'])),7)
        for plan in ('ends','three','mv09e'):
            self.assertEqual(support(PLANS[plan]),GRID)
        self.assertEqual(len(support(DENSE)),17)

    def test_disjoint_midpoint_stencils(self):
        self.assertEqual(len(support(MIDPOINTS)),8)
        self.assertTrue(set(GRID).isdisjoint(support(MIDPOINTS)))

    def test_no_hidden_center(self):
        data={(key,2):dict.fromkeys(METRICS,0.) for key in ORDER}
        self.assertEqual(choose('high',data,Limits(.05)),ORDER[0])
        data[ORDER[0],0]=dict.fromkeys(METRICS,0.)
        with self.assertRaises(ValueError):
            choose('high',data,Limits(.05))

    def test_unresolved_and_nonfinite(self):
        data={(key,2):dict.fromkeys(METRICS,0.) for key in ORDER}
        data[REF,2]['rms']=.021
        self.assertIsNone(choose('high',data,Limits(.05)))
        data[REF,2]['rms']=math.nan
        with self.assertRaises(ValueError):
            choose('high',data,Limits(.05))

    def test_break_even(self):
        self.assertEqual(recover(10.,7.,2.),2)
        self.assertEqual(recover(10.01,7.,2.),3)
        self.assertIsNone(recover(10.,1.,1.))
        self.assertIsNone(recover(10.,1.,2.))
        with self.assertRaises(ValueError):
            recover(10.,math.nan,1.)


class ArchiveTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base=read(PRIOR/'stencils.csv')
        cls.mid=read(ARCHIVE/'midpoints.csv')
        cls.bench=read(ARCHIVE/'benchmark.csv')
        cls.live=read(ARCHIVE/'high/runs.csv')
        cls.rows,cls.stress,cls.diag=analyze(cls.base,cls.mid,cls.bench,cls.live)

    def test_campaign_shape(self):
        self.assertEqual((len(self.mid),len(self.live),len(self.bench)),(192,120,108))
        self.assertEqual(len(self.rows),len(CASES)*len(PLANS))
        self.assertEqual(len(self.stress),len(self.rows)*len(G_LIMITS))
        self.assertEqual(len(self.diag),len(CASES)*len(ORDER)*len(DENSE))

    def test_mv09e_reproduced(self):
        previous=read(PRIOR/'intervals.csv')
        for r in self.rows:
            if r['plan']=='mv09e':
                old=next(x for x in previous if x['study']==r['study'])
                self.assertEqual(r['selected'],old['selected'])
                self.assertAlmostEqual(r['qualification_s'],float(old['qualification_s']),places=6)

    def test_no_held_out_data_in_live_choice(self):
        for name in CASES:
            archive=evidence(self.base+self.mid,name,'high')
            fresh=evidence(self.live,name,'high')
            self.assertEqual(len(archive),20)
            a=qualify(name,'high',archive)[0]
            b=qualify(name,'high',fresh)[0]
            self.assertEqual(a['selected'],b['selected'])
            with self.assertRaises(ValueError):
                qualify(name,'high',archive[:-1])
            with self.assertRaises(ValueError):
                qualify(name,'high',archive+evidence(self.mid,name,'dense'))

    def test_cu_screen_differs_from_raw_error(self):
        row=next(x for x in self.rows if x['study']=='Cu' and x['plan']=='center')
        self.assertEqual(row['selected'],label((REFERENCE,'laplace')))
        self.assertTrue(row['miss'])
        self.assertGreater(row['max_screen_g'],.05)
        self.assertLess(row['max_g'],.05)
        self.assertFalse(row['raw_miss'])
        self.assertIsNone(row['break_even'])

    def test_missing_and_corrupt_rows(self):
        with self.assertRaises(ValueError):
            analyze(self.base,self.mid[:-1],self.bench,self.live)
        data=evidence(self.base+self.mid,'Cu','dense')
        for k in ('voltage_v','mesh','current_residual','tolerance'):
            with self.subTest(k=k),self.assertRaises(ValueError):
                prepare('Cu','dense',data[:-1]+[dict(data[-1],**{k:'nan'})])
        bad=[dict(self.bench[0],elapsed_s='nan')]+self.bench[1:]
        with self.assertRaises(ValueError):
            timings(bad[0]['study'],bad,self.base)

    def test_no_payout_for_reference_or_miss(self):
        for r in self.rows:
            if r['selected']==label(REF) or r['status']!='passed':
                self.assertIsNone(r['break_even'])
        counts=aggregate(self.rows,self.stress)
        high=next(c for c in counts if c['plan']=='high')
        self.assertEqual(high['defaults']['missed'],0)
        self.assertEqual(high['references'],10)

    def test_sensitivity_to_sampling_locations(self):
        rows=[r for r in self.stress if r['plan']=='high' and r['miss']]
        self.assertEqual([(r['study'],r['g_limit']) for r in rows],[('W_Li',.11)])
        self.assertTrue(rows[0]['midpoint_miss'])
        self.assertFalse(rows[0]['raw_miss'])
        self.assertGreater(rows[0]['max_screen_g'],.11)
        both=[r for r in self.stress if r['plan']=='center_high']
        self.assertEqual(sum(r['status']=='unresolved' for r in both),3)
        self.assertFalse(any(r['miss'] for r in both))
