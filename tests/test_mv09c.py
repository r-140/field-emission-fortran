"""Joint error accounting, independent forcing and matched-current diagnostics."""
import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import read
from mv08b2_report import select
from mv09b import Point, REFERENCE, CURVED
from mv09c import ARCHIVE, TOLS, solve, remaining, combined
from mv09c_report import (PRIOR, LAW_ARCHIVE, archived, branches, joint, check_roots,
                          derivative, decompose, stencil_results)


class BudgetTest(unittest.TestCase):
    point=Point(4.,20.,'W_Li',8.)

    def test_product_budget(self):
        for t in TOLS:
            for a in (0.,.04,t):
                self.assertAlmostEqual(combined(a,remaining(t,a)),t)
        self.assertAlmostEqual(combined(.04,.04),.0816)
        self.assertEqual(remaining(.05,.06),0.)

    def test_both_signed_paths(self):
        r=decompose(100.,80.,130.,100.)
        self.assertTrue(r['masked'])
        self.assertAlmostEqual(r['log_law_p']+r['log_vacuum_at_law'],0.)
        self.assertAlmostEqual(r['log_vacuum_er']+r['log_law_at_solver'],0.)
        self.assertFalse(decompose(100.,99.999,100.002,100.)['masked'])
        self.assertFalse(decompose(110.,80.,130.,100.)['masked'])
        with self.assertRaises(ValueError):
            decompose(0.,80.,130.,100.)

    def test_derivative_of_power(self):
        v=19.
        h=.0025
        currents={j:3*math.exp(7*j*h) for j in (-2,-1,0,1,2)}
        slope,shift=derivative(currents,v,h)
        self.assertAlmostEqual(slope,21/v,places=7)
        self.assertLess(shift,.001)

    def test_invalid_budget_and_unqualified_geometry(self):
        for t in (math.inf,0,-1,math.nan):
            with self.assertRaises(ValueError):
                solve(self.point,tolerance=t)
        with patch('mv09c.CurrentPair') as constructor:
            r=solve(Point(3.,10.,'Pt',6.78))
            self.assertEqual(r['status'],'unsupported')
            self.assertIsNone(r['current_na'])
            constructor.assert_not_called()

    def test_joint_does_not_spend_twice(self):
        with patch('mv09c.CurrentPair') as constructor, \
             patch('mv09c.select_law',return_value=(CURVED,'within_limit',.09)):
            def route(c,mode,t,r):
                self.assertEqual(c.law,CURVED)
                self.assertLess(t,.008)
                r.update(status='ok',selected='poisson',current_na=12.,reason='over_limit')
            constructor.return_value.route.side_effect=route
            ans=solve(self.point,tolerance=.10)
            self.assertEqual(ans['solver'],'poisson')
            self.assertAlmostEqual(ans['joint_estimate'],.092)

    def test_failed_shortcut_and_forcing(self):
        def fail_then_retry(c,mode,t,r):
            if c.law==CURVED:
                r.update(status='unconverged',detail='failed')
            else:
                r.update(status='ok',current_na=100.,reason='forced',selected=mode)
        with patch('mv09c.CurrentPair') as constructor, \
             patch('mv09c.select_law',return_value=(CURVED,'within_limit',.09)):
            constructor.return_value.route.side_effect=fail_then_retry
            r=solve(self.point,tolerance=.15)
            self.assertEqual((r['law'],r['solver']),(REFERENCE,'poisson'))
            self.assertEqual(constructor.call_count,2)
            r=solve(self.point,solver='laplace',tolerance=.15)
            self.assertEqual(r['solver'],'laplace')
            self.assertIsNone(r['joint_estimate'])
            r=solve(self.point,law=CURVED,solver='laplace')
            self.assertEqual(r['status'],'unconverged')
            self.assertIsNone(r['current_na'])


class JointArchive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.old=read(PRIOR/'runs.csv')
        cls.groups=list(archived(cls.old,read(LAW_ARCHIVE/'probes.csv')))
        cls.auto=read(ARCHIVE/'automatic.csv')
        cls.raw=read(ARCHIVE/'stencils.csv')
        cls.trials=read(ARCHIVE/'root_trials.csv')
        cls.tight=read(ARCHIVE/'tight.csv')
        cls.roots=check_roots(cls.trials,cls.tight)

    def test_matching_archive(self):
        table=list(branches(self.groups))
        self.assertEqual(len(table),232)
        self.assertFalse(any(r['masked'] for r in table))
        data=list(joint(self.auto,self.groups,self.old))
        self.assertEqual(len(data),87)
        self.assertEqual(sum(r['independent_failure'] for r in data),4)
        self.assertFalse(any(r['false_accept'] for r in data))
        self.assertTrue(any(r['law']==CURVED and r['solver']=='laplace' for r in data))

    def test_tampered_selection(self):
        for k,v in [('law_cost',.1),('current_na',1.),('solver','poisson')]:
            with self.assertRaises(ValueError):
                list(joint([{**self.auto[0],k:v}]+self.auto[1:],self.groups,self.old))

    def test_local_brackets_and_refinement(self):
        x,y=(self.roots[k].field_v_nm for k in ('match','refined'))
        self.assertLess(abs(x-y),.001)
        self.assertTrue(6.78<x<6.79)
        with self.assertRaises(ValueError):
            check_roots([r for r in self.trials if r['is_root']=='True'],self.tight)

    def test_equal_current_different_observables(self):
        results,profiles=stencil_results(self.raw,self.roots)
        self.assertEqual(len(results),88)
        self.assertEqual(len(profiles),1104)
        for label in ('match','refined'):
            r=select(results,study=label,law='fn',solver='laplace')
            self.assertLess(abs(r['relative_error']),1e-7)
            self.assertLess(r['slope_error'],-.35)
            self.assertGreater(r['rms_error'],.34)
            self.assertGreater(r['shape_tv'],.15)
            self.assertFalse(r['masked'])

    def test_density_integral_and_stencil_guards(self):
        for k,v in [('laplace_density_a_m2','[0]'),('laplace_current_na',1.),
                    ('voltage_v',2.),('charge_residual',.002)]:
            with self.assertRaises(ValueError):
                stencil_results([{**self.raw[0],k:v}]+self.raw[1:],self.roots)


if __name__=='__main__':
    unittest.main()
