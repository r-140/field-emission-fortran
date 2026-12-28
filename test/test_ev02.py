"""Run with python -m unittest discover -s test -p test_ev02.py."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"viz"))
from ev02 import measurements, metrics
from ev02_field import field, solve_surface


class TestComparison(unittest.TestCase):
    def test_isolated_sphere(self):
        # A distant mirror plane approaches the isolated unit-potential sphere.
        t = np.linspace(0, np.pi, 129)
        f, area = solve_surface(4*np.sin(t), 4*np.cos(t), 1e9)
        np.testing.assert_allclose(f, .25, rtol=6e-5)
        self.assertAlmostEqual(area.sum()/(64*np.pi), np.cos(np.pi/256), places=12)

    def test_gap_and_mesh(self):
        a, _ = field(5, 64)
        b, _ = field(80, 64)
        fine, _ = field(5, 128)
        self.assertGreater(a[0], b[0])
        self.assertAlmostEqual(fine[0], .38890431, places=6)
        self.assertLess(abs(a[0]/fine[0]-1), .001)

    def test_denominator_and_mask(self):
        scores = metrics(np.array([np.nan, -1, 1, 2, 4]), np.array([4, 3, 5, 4, 2]), 2)
        np.testing.assert_allclose(scores, [2, 2, 2, 75, np.log10(2)])

    def test_invalid_prediction(self):
        with self.assertRaises(ValueError):
            metrics(np.array([2]), np.array([np.nan]), 2)

    def test_measured_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"data.csv"
            with path.open("w") as out:
                rows = csv.writer(out)
                rows.writerow(["series","gap_nm","voltage_v","current_na"])
                for gap in (5,10,15,20,25,30,50,80):
                    for i in range(101):
                        rows.writerow(["measured",gap,i,"" if gap==5 and i>=64 else i])
                    rows.writerow(["author_MG",gap,0,999])
            result = measurements(path)
            self.assertEqual(len(result[5][0]),101)
            self.assertTrue(np.isnan(result[5][1][-1]))
