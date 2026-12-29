"""Checks for EV-03 geometry controls and independent emission quadrature."""
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'viz'))
from ev02_field import field, panels
from ev03 import BASE, CASES, GAPS, LEVELS, comparisons, crossings, status, summarize
from ev03_reference import currents


class TestEV03(unittest.TestCase):
    def test_baseline_geometry_and_field(self):
        expected = panels(64)
        actual = panels(64, **BASE.kwargs())
        for a,b in zip(actual, expected):
            np.testing.assert_array_equal(a,b)
        f,a = field(5,64, **BASE.kwargs())
        prev,area = field(5,64)
        np.testing.assert_array_equal(f,prev)
        np.testing.assert_array_equal(a,area)
        self.assertAlmostEqual(f[0], .3888546744, places=9)

    def test_geometry_controls(self):
        for case in CASES[1:]:
            self.assertEqual(sum(a!=b for a,b in zip(case.kwargs().values(),BASE.kwargs().values())), 1)
            r,z = panels(64, **case.kwargs())
            self.assertAlmostEqual(r[0], 0.)
            self.assertAlmostEqual(z[0], 0.)
            self.assertAlmostEqual(z[-1], -case.height)
            self.assertAlmostEqual(r[-1], 0.)
        with self.assertRaises(ValueError):
            panels(64,radius=4.,height=1.)
        a,_ = field(5,64, radius=8.)
        b,_ = field(5,64)
        self.assertLess(a[0], b[0])
        # Radius-scaled clustering keeps the wide-apex neck resolved.
        wide,_ = field(5,128,radius=16.,flank_spacing=4.)
        self.assertTrue(np.all(wide>=0))
        self.assertLess(wide[0],a[0])

    def test_crossings(self):
        data = crossings(Path(__file__).resolve().parents[1]/'experiments/ev01/summary.csv')
        self.assertEqual(tuple(data), GAPS)
        np.testing.assert_array_equal(data[5], [25.3192,27.492,31.3541])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'bad.csv'
            path.write_text('gap_nm,v_at_2na,v_at_10na,v_at_50na\n5,2,1,3\n')
            with self.assertRaises(ValueError):
                crossings(path)

    def test_reference_law(self):
        # Fortran regression from test_ev02.f90. Independent Gauss quadrature
        # should match within the numerical approximation of the Fortran rule.
        actual = currents(20.,np.array([.38890431]),np.array([1.]))
        np.testing.assert_allclose(actual,[4.73769817,674.035193],rtol=2e-6)
        np.testing.assert_allclose(currents(20.,np.array([.25,.25]),np.array([1.,2.])),
                                   currents(20.,np.array([.25]),np.array([3.])),rtol=1e-12)
        np.testing.assert_array_equal(currents(0.,np.array([.25]),np.array([1.])),[0.,0.])
        self.assertTrue(np.all(np.isnan(currents(50.,np.array([.1,.4]),np.ones(2)))))
        f,a = field(5,64)
        np.testing.assert_allclose(currents(25.,f,a,order=128),currents(25.,f,a,order=256),rtol=1e-8)

    def test_flank_spacing_sensitivity(self):
        data = crossings(Path(__file__).resolve().parents[1]/'experiments/ev01/summary.csv')
        # Double the clustering length while holding the physical geometry fixed.
        for radius in (3.,8.,12.,16.):
            for gap in (5,80):
                f,a = field(gap,128,radius=radius,flank_spacing=radius/4)
                g,b = field(gap,128,radius=radius,flank_spacing=radius/2)
                self.assertLess(abs(g.max()/f.max()-1),1e-6)
                p = currents(data[gap][1],f,a)
                q = currents(data[gap][1],g,b)
                np.testing.assert_allclose(q,p,rtol=1e-5)

    def test_matching_masks_and_summary(self):
        self.assertEqual(status(np.nan,1.,.4,.4,50.), 'invalid_domain')
        self.assertEqual(status(0.,0.,.2,.2,1.), 'unresolved')
        groups={g:np.array([1.,2.,3.]) for g in GAPS}
        p={(c.name,g,n):np.array([LEVELS,LEVELS],dtype=float) for c in CASES for g in GAPS for n in (64,128)}
        peaks={k: .2 for k in p}
        p['R3',5,128][:,0]=np.nan
        peaks['R3',5,128]=np.nan
        rows=list(comparisons(groups,p,peaks,'reference'))
        summary=list(summarize(rows))
        base=next(r for r in summary if r['case']=='baseline' and r['law']=='MG' and r['target_na']=='all')
        self.assertEqual(base['count'],24)
        self.assertEqual(base['median_ratio'],1.)
        self.assertEqual(base['rms_decades'],0.)
        masked=next(r for r in summary if r['case']=='R3' and r['law']=='MG' and r['target_na']=='all')
        self.assertEqual(masked['count'],21)
        self.assertEqual(masked['field_solver_failure'],3)


if __name__ == '__main__':
    unittest.main()
