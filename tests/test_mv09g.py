"""Frozen decisions, numerical control independence and transfer regression."""
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import read
from mv09b import REFERENCE
from mv09d_design import HOLDOUT
from mv09e_policy import ORDER, REF, METRICS
from mv09e_report import label
from mv09e_sweep import CASES as PREVIOUS
from mv09f_report import G_LIMITS
from mv09f_sweep import support
from mv09g_sweep import (ARCHIVE, CASES, CENTERS, H, LEVELS, PILOT, TIGHT, TIGHT_GRID,
                          TIGHT_CASES)
from mv09g_report import (analyze, centers_for, controls_for, prepare, sparse_selection,
                           stats)


class DesignTest(unittest.TestCase):
    def test_new_geometries_and_width(self):
        old={(p.radius_nm,p.gap_nm) for p in HOLDOUT.values()}
        old.update((p.radius_nm,p.gap_nm) for p,_,_ in PREVIOUS.values())
        for p,h,_ in CASES.values():
            self.assertNotIn((p.radius_nm,p.gap_nm),old)
            self.assertFalse(p.eligible())
            self.assertFalse(p.case(REFERENCE).eligible())
            self.assertGreater(h*8,4*max(step for _,step,_ in PREVIOUS.values()))

    def test_normalized_plan(self):
        self.assertEqual(centers_for('center_high'),(0,4))
        self.assertEqual(centers_for('dense'),CENTERS)
        self.assertEqual(support(PILOT),tuple(range(-2,7)))
        self.assertEqual(len(support(CENTERS)),13)
        self.assertEqual(len(TIGHT_GRID),21)

    def test_refined_controls(self):
        for name,(p,h,_) in TIGHT_CASES.items():
            self.assertEqual(h*2,H)
            self.assertEqual(p,CASES[name][0])
        for c in LEVELS.values():
            for attr in ('mesh','groups','segments'):
                self.assertGreater(getattr(TIGHT,attr),getattr(c,attr))
            for attr in ('max_step','tolerance','rtol'):
                self.assertLess(getattr(TIGHT,attr),getattr(c,attr))


class ArchiveTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw=read(ARCHIVE/'stencils.csv')
        cls.tight=read(ARCHIVE/'controls.csv')
        cls.main,cls.stress,cls.diag=analyze(cls.raw,cls.tight)

    def test_archive_shape(self):
        self.assertEqual(len(self.raw),208)
        self.assertEqual(len(self.tight),84)
        self.assertEqual(len(self.main),20)
        self.assertEqual(len(self.stress),20*len(G_LIMITS))
        self.assertEqual(len(self.diag),len(CASES)*len(CENTERS)*len(ORDER))

    def test_pilot_needs_no_third_grid_or_low_end(self):
        for name in CASES:
            full=[r for r in self.raw if r['study']==name]
            pilot=[r for r in full if int(r['step']) in support(PILOT)]
            choice=sparse_selection(name,pilot)
            row=next(r for r in self.main if r['study']==name and r['plan']=='center_high')
            self.assertEqual(row['selected'],label(choice))
            with self.assertRaises(ValueError):
                sparse_selection(name,full)
            with self.assertRaises(ValueError):
                sparse_selection(name,pilot[:-1])

    def test_reject_modified_reference(self):
        for k in ('mesh','tolerance','segments','voltage_v','max_step','phi_ev','charge_residual'):
            bad=[dict(self.tight[0],**{k:'nan'})]+self.tight[1:]
            with self.subTest(k=k),self.assertRaises(ValueError):
                controls_for(bad[0]['study'],bad)

    def test_omissions_are_not_passes(self):
        with self.assertRaises(ValueError):
            analyze(self.raw[:-1],self.tight)
        with self.assertRaises(ValueError):
            analyze(self.raw,self.tight[1:])
        bad=[dict(self.tight[1])]+self.tight[1:]
        with self.assertRaises(ValueError):
            analyze(self.raw,bad)

    def test_regime_contrast(self):
        values=[r['suppression'] for r in self.diag if r['branch']==label(REF)]
        self.assertTrue(all(0<x<1 for x in values))
        self.assertLess(min(values),.001)
        self.assertGreater(max(values),.1)

    def test_extrema_against_all_centers(self):
        for row in self.main:
            if row['selected']=='none':
                continue
            block=[r for r in self.diag if r['study']==row['study'] and r['branch']==row['selected']]
            for metric in METRICS:
                errs={d['step']:abs(d['error_'+metric]) for d in block}
                self.assertAlmostEqual(max(errs.values()),row['tight_max_'+metric])
                self.assertAlmostEqual(max(errs.values()),errs[row['tight_peak_'+metric]])
                self.assertGreaterEqual(row['screen_gap_'+metric],0.)

    def test_unresolved_not_counted_as_miss(self):
        rows=[dict(status='unresolved',miss=None,tight_failure=None,selected='none',dense='none')]
        s=stats(rows)
        self.assertEqual(s['unresolved'],1)
        self.assertEqual(s['screen_misses'],0)
        self.assertEqual(s['tight_failures'],0)

    def test_transfer_and_reserves(self):
        default=stats([r for r in self.main if r['plan']=='center_high'])
        self.assertEqual(default['selections'],{label(REF):3,label((REFERENCE,'laplace')):1})
        self.assertEqual(default['changed_vs_dense'],0)
        self.assertEqual(default['tight_failures'],0)
        trial=[r for r in self.stress if r['plan']=='center_high']
        self.assertEqual(stats(trial)['unresolved'],8)
        self.assertEqual(stats(trial)['tight_failures'],0)
        misses=[r for r in trial if r['miss']]
        self.assertEqual(len(misses),4)
        self.assertTrue(all('g@-4' in r['missed_screens'] for r in misses))
        ends=stats([r for r in self.stress if r['plan']=='ends'])
        self.assertEqual(ends['changed_vs_dense'],0)
        self.assertEqual(ends['unresolved'],10)
