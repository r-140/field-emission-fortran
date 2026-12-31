"""Independence, completeness, guard behaviour and boundary regression."""
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import read, LAWS
from mv08b6 import MATERIALS
from mv09b import REFERENCE
from mv09c import solve
from mv09d_design import ARCHIVE, HOLDOUT, TrialPoint, design
from mv09d_report import (audit_decisions, check_refinement, fixed, score,
                          summarize, transitions)


class IndependentTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.trials=read(ARCHIVE/'brackets.csv')
        cls.points=design(cls.trials)
        cls.rows=read(ARCHIVE/'decisions.csv')
        cls.idx=audit_decisions(cls.rows,cls.points)
        cls.raw=read(ARCHIVE/'stencils.csv')
        cls.models=fixed(cls.raw,cls.points)
        cls.scores=list(score(cls.points,cls.idx,cls.models))

    def test_quarantine(self):
        self.assertEqual(len(set(HOLDOUT.values())),12)
        for p in self.points.values():
            self.assertFalse(p.eligible())
            self.assertTrue(TrialPoint(**vars(p)).eligible())
            for law in LAWS:
                self.assertFalse(p.case(law).eligible())
            if p.metal in ('Cu','Ni'):
                self.assertNotIn(p.metal,MATERIALS)
                self.assertEqual(solve(p)['status'],'unsupported')

    def test_guards(self):
        summary=summarize(self.idx,self.models,self.scores)
        self.assertEqual(summary['guarded'],{'ok':36,'unsupported':12})
        self.assertEqual(len(self.idx),112)
        self.assertEqual(len(self.models),80)
        self.assertEqual(len(self.scores),60)

    def test_bracket_requires_controls(self):
        with self.assertRaises(ValueError):
            design([r for r in self.trials if r['is_root']=='True'])

    def test_no_dropped_or_duplicate_decision(self):
        for rows in (self.rows[:-1],self.rows+[self.rows[0]],self.rows[1:]+[self.rows[1]]):
            with self.assertRaises(ValueError):
                audit_decisions(rows,self.points)

    def test_detect_changed_route(self):
        bad=[dict(r) for r in self.rows]
        next(r for r in bad if r['mode']=='trial')['solver_reason']='forced'
        with self.assertRaises(ValueError):
            audit_decisions(bad,self.points)

    def test_detect_invalid_stencil(self):
        for key,value in [('voltage_v','1'),('mesh','99'),('charge_residual','nan'),
                          ('poisson_spot_rms_nm','0'),('phi_ev','0')]:
            bad=[dict(r) for r in self.raw]
            bad[0][key]=value
            with self.subTest(key=key),self.assertRaises(ValueError):
                fixed(bad,self.points)

    def test_fixed_voltage_refinement(self):
        probes=read(ARCHIVE/'fine_probes.csv')
        rows=list(check_refinement(probes,self.raw,self.idx,self.models))
        self.assertEqual(len(rows),4)
        self.assertFalse(any(r['changed'] for r in rows))
        probes[0]['field_v_nm']='7.5'
        with self.assertRaises(ValueError):
            list(check_refinement(probes,self.raw,self.idx,self.models))

    def test_current_does_not_qualify_slope(self):
        chosen=[s for s in self.scores if s['sample']=='holdout' and s['shortcut']]
        self.assertTrue(any(r['miss_g'] and not r['false_current'] for r in chosen))
        self.assertTrue(all(r['law']!=REFERENCE or r['solver']!='poisson' for r in chosen))

    def test_signed_switching_artifact(self):
        rows=list(transitions(self.idx,self.models))
        self.assertEqual(len(rows),8)
        self.assertTrue(all(r['switch'] and r['fixed_na_v']>0 for r in rows))
        pt=[r for r in rows if r['study'].startswith('supply') and r['log_step']==.0025]
        self.assertEqual(len(pt),2)
        for r in pt:
            self.assertLess(r['switched_na_v'],0.)
            self.assertLess(r['live_na_v'],0.)
            self.assertLess(r['fine_replay_na_v'],0.)
            self.assertGreater(r['reference_na_v'],0.)
