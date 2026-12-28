"""Run from the root with python -m unittest test.test_ev01."""
import math
import os
from pathlib import Path
import unittest

from viz.ev01 import checked, crossing, fn, import_sheet, match, workbook


class TestImport(unittest.TestCase):
    def test_log_units(self):
        x, y = fn(2, 4)
        self.assertEqual(x, .5)
        self.assertAlmostEqual(y, 0)
        self.assertAlmostEqual(fn(2, 4e-9)[1], -9*math.log(10))

    def test_domain(self):
        for v, i in [(0, 1), (-1, 1), (2, None), (2, -1), (2, 0)]:
            self.assertEqual(fn(v, i), (None, None))

    def test_integrity(self):
        with self.assertRaises(ValueError):
            checked(b"modified", "0"*64)

    def test_alignment(self):
        points = [dict(x=None, y=None, published=False), dict(x=.04, y=-5, published=False)]
        with self.assertRaises(ValueError):
            match(points, .04, -4)
        match(points, .040004, -5.000004)
        self.assertTrue(points[1]["published"])
        with self.assertRaises(ValueError):
            match(points, .04, -5)

    def test_no_interpolation_across_missing(self):
        points = [dict(voltage_v=v, current_na=i) for v, i in enumerate([1, None, 3])]
        with self.assertRaises(ValueError):
            crossing(points, 2)

    @unittest.skipUnless(os.getenv("EV01_SOURCE"), "Set EV01_SOURCE for the full import")
    def test_release(self):
        curves = import_sheet(workbook(Path(os.environ["EV01_SOURCE"])))
        for kind, count, published in [("measured", 771, 179), ("author_MG", 1107, 467)]:
            rows = [r for (gap, k), pts in curves.items() if k == kind for r in pts]
            self.assertEqual(sum(r["current_na"] is not None for r in rows), count)
            self.assertEqual(sum(r["published"] for r in rows), published)
        self.assertEqual(curves[5, "measured"][0]["current_na"], -.05974)
        self.assertAlmostEqual(crossing(curves[5, "measured"], 2), 25.3192, places=4)
        self.assertAlmostEqual(crossing(curves[80, "measured"], 2), 50.823, places=4)
