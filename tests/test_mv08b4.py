"""Matched comparisons, independent quadrature and archived B.4 limits."""
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import read, LAWS
from mv08b4 import ARCHIVE, joint_jobs
from mv08b4_materials import intermediate_voltage, material_jobs
from mv08b4_planar import PLANAR, build_reference, point, reference, slope
from mv08b4_report import joint, load_cases, materials, reference_errors, select


class JointStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.high,cls.metals=load_cases(ARCHIVE)

    def test_matched_design(self):
        self.assertEqual(len(self.high),40)
        self.assertEqual(len(self.metals),48)
        self.assertEqual(len(joint_jobs('gauss')),8)
        self.assertEqual(len(joint_jobs('legacy')),4)
        self.assertTrue(all(r['status']=='ok' for r in self.high+self.metals))
        self.assertEqual(len({(r['method'],r['run_id']) for r in self.high}),40)

    def test_frozen_controls(self):
        for key in ('voltage_v','launch_nm','soft_nm','segments','tolerance'):
            with self.subTest(key=key),self.assertRaises(ValueError):
                joint([{**self.high[0],key:'0'}]+self.high[1:])

    def test_missing_and_duplicate(self):
        with self.assertRaises(ValueError):
            joint(self.high+self.high[:1])
        unresolved=[dict(r) for r in self.high]
        unresolved[0]['poisson_status']='unresolved'
        self.assertEqual(sum(r['status']=='missing' for r in joint(unresolved)),5)

    def test_ratio_and_classification(self):
        rows=joint(self.high)
        self.assertEqual(len(rows),80)
        for r in rows:
            self.assertAlmostEqual(r['interaction'],
                r['both']*r['base']/(r['groups_only']*r['mesh_only'])-1)
            self.assertEqual(r['status']=='within_screen',r['max_abs_step']<=r['tolerance'])
        failed=[r for r in rows if r['status']=='outside_screen']
        self.assertEqual(len(failed),6)
        self.assertTrue(all(r['method']=='legacy' and r['solver']=='poisson' for r in failed))

    def test_material_identity_and_bias(self):
        jobs=material_jobs()+material_jobs(True)
        self.assertEqual(len(jobs),40)
        self.assertEqual(len({j['run_id'] for j in jobs}),len(jobs))
        rows=materials(self.metals)
        for d in (5,20,80):
            for law in LAWS:
                cases=[r for r in rows if int(r['gap_nm'])==d and r['law']==law]
                self.assertEqual(len({r['phi_ev'] for r in cases}),4)
                self.assertEqual(len({float(r['voltage_v']) for r in cases}),1)
                if d==20:
                    self.assertAlmostEqual(float(cases[0]['voltage_v']),intermediate_voltage())
                self.assertGreater(select(cases,metal='W_Li')['poisson_na'],
                                   select(cases,metal='Pt')['poisson_na'])

    def test_reference_agreement(self):
        s=reference_errors(ARCHIVE,self.high+self.metals)
        self.assertEqual(s['cap_checks'],44)
        self.assertEqual(s['slope_pairs'],144)
        self.assertLess(s['max_planar_relative'],2e-7)
        self.assertLess(s['max_absolute_theta'],1e-8)
        self.assertLess(s['max_relative_slope'],1e-7)

    def test_crossing_brackets_are_closed(self):
        roots=read(ARCHIVE/'thresholds.csv')
        self.assertEqual(len(roots),36)
        self.assertEqual(sum(r['status']=='verified' for r in roots),20)
        for r in roots:
            if r['status']=='verified':
                self.assertLess(float(r['lo_v']),float(r['voltage_v']))
                self.assertGreater(float(r['hi_v']),float(r['voltage_v']))
                self.assertAlmostEqual(float(r['error_root']),.05,places=7)
            else:
                self.assertEqual(r['status'],'no_sampled_crossing')
                self.assertEqual(r['voltage_v'],'')

    def test_log_slope(self):
        f,h=4.,.005
        values={x:(0.,3*math.log(x)) for x in (f*math.exp(-h),f*math.exp(h))}
        self.assertAlmostEqual(slope(values,f,h,1),3.)

    @unittest.skipUnless(shutil.which(os.environ.get('FC','gfortran')),'Fortran compiler unavailable')
    def test_live_fortran_reference(self):
        with tempfile.TemporaryDirectory() as d:
            exe=build_reference(d)
            data=reference(exe,[f'{i} 4.5 640 80 0\n' for i in range(1,4)])
            for law,values in zip(PLANAR,data):
                for a,b in zip(point(law,4.5,80,8.),values):
                    self.assertLess(abs(a-b),2.e-7)
            with self.assertRaises(RuntimeError):
                reference(exe,['2 4.5 2000 80 0\n'])


if __name__=='__main__':
    unittest.main()
