"""Validity-map tests: evidence separation, cancellation and reproducibility."""
import csv
import gzip
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08 import (Atlas,cancellation,control_predictions,derivatives,local_predictions,
                  paths_status,relative_error,screen,tip_map)
from ev06_planar import log_emission,solve_planar


class ValidityScreen(unittest.TestCase):
    def test_log_space_signed_error(self):
        self.assertAlmostEqual(relative_error(-601.,-600.),math.expm1(-1.))
        self.assertIsNone(relative_error(None,0.))

    def test_unknown_does_not_pass_as_refined(self):
        self.assertEqual(screen(0.,0.,None,None,.05),'observed_pass_unqualified')
        self.assertEqual(screen(None,0.,0.,0.,.05),'not_evaluated')
        self.assertEqual(paths_status(['not_evaluated','observed_pass_unqualified']),
                         'hold_incomplete_or_sensitive')

    def test_sensitivity_crosses_threshold(self):
        self.assertEqual(screen(math.log(1.049),0.,.001,.001,.05),'threshold_sensitive')
        self.assertEqual(screen(math.log(1.02),0.,.001,.001,.05),'within_refinement_screen')
        self.assertEqual(screen(math.log(.9),0.,.001,.001,.05),'outside_refinement_screen')

    def test_cancellation_rejected(self):
        v=dict(LF=0.,LM=3.,PF=-1.,PM=0.)
        self.assertTrue(cancellation(v,.05))
        self.assertIsNone(cancellation(dict(LF=0.,PM=0.),.05))
        with tempfile.TemporaryDirectory() as d:
            atlas=Atlas(Path(d))
            p=atlas.point('sample',geometry='planar_diode',campaign='test',evidence='test')
            atlas.four_models(p,'current_density',v)
            self.assertEqual(atlas.four[-1]['joint_5pct'],'reject_in_screen')
            self.assertEqual(atlas.four[-1]['error_lf_pm'],0.)
            atlas.save(Path(d))
            with gzip.open(Path(d)/'joint-screen.csv.gz','rt') as f:
                r=next(csv.DictReader(f))
            self.assertEqual(r['joint_5pct'],'reject_in_screen')
            self.assertEqual(r['automatic_selection'],'disabled_MV08')

    def test_all_current_paths_pass_but_missing_observables_hold(self):
        with tempfile.TemporaryDirectory() as d:
            atlas=Atlas(Path(d))
            p=atlas.point('sample',geometry='planar_diode',campaign='test',evidence='test')
            atlas.four_models(p,'current_density',dict(LF=0.,LM=0.,PF=0.,PM=0.))
            atlas.save(Path(d))
            with gzip.open(Path(d)/'joint-screen.csv.gz','rt') as f:
                self.assertEqual(next(csv.DictReader(f))['joint_5pct'],'hold_incomplete_or_sensitive')

    def test_duplicate_keys_rejected(self):
        atlas=Atlas(Path('.'))
        p=atlas.point('same')
        with self.assertRaises(ValueError):
            atlas.point(p)
        with self.assertRaises(ValueError):
            atlas.compare(p,'current','a','b',0.,0.,-1.,0.)


class DirectControls(unittest.TestCase):
    def test_legacy_planar_emission_hook_is_identical(self):
        for law in ('fn','planar_mg','energy_resolved'):
            old=solve_planar(40,5,4.5,law)
            new=solve_planar(40,5,4.5,law,emission_fn=log_emission)
            self.assertEqual(old,new)

    def test_local_reference_and_derivative(self):
        f=5.;phi=4.5
        a,tail=local_predictions(f,phi,32)
        b,_=local_predictions(f,phi,64)
        np.testing.assert_allclose(a,b,rtol=0,atol=1e-7)
        self.assertLess(tail,1e-6)
        eta=derivatives(lambda x:local_predictions(x,phi,64)[0],f,1e-4)
        # FN derivative follows directly from ln J = const+2ln F-C/F.
        from ev03_reference import FN_B
        self.assertAlmostEqual(eta[0],2+FN_B*1e-9*phi**1.5/f,places=6)

    def test_poisson_ER_has_own_charge_closure(self):
        logs,fields=control_predictions(400.,80.,4.5,64)
        self.assertTrue(np.all(logs[::2]>=logs[1::2]))
        self.assertTrue(np.all(fields[::2]>=fields[1::2]))
        self.assertNotEqual(fields[3],fields[5])
        self.assertNotEqual(logs[3],logs[5])

    def test_archived_tip_mismatch_rejected(self):
        class Fixture(Atlas):
            def read(self, rel):
                if rel=='mv06/tip-pairs.csv':
                    base={k:'1' for k in ('gap_nm','nominal_first_ring_v_nm','mesh','groups','segments',
                                          'launch_nm','soft_nm','rtol','max_step','tolerance','voltage_v','phi_ev')}
                    return [dict(base,law='fn'),dict(base,law='planar_mg',voltage_v='2')]
                return []
        with self.assertRaisesRegex(ValueError,'mismatched tip controls'):
            tip_map(Fixture(Path('.')))


class ArchivedAtlas(unittest.TestCase):
    def test_coverage_and_no_automatic_selection(self):
        folder=ROOT/'experiments/mv08'
        with gzip.open(folder/'points.csv.gz','rt') as f:
            points={r['point_id']:r for r in csv.DictReader(f)}
        self.assertEqual(len([r for r in points.values() if r['campaign']=='local_planar']),800)
        self.assertEqual(len([r for r in points.values() if r['campaign']=='classical_ER_control']),64)
        self.assertTrue(any(r['evidence']=='incomplete_reference_campaign' for r in points.values()))
        self.assertTrue(all(r['bias_condition']=='fixed_terminal_with_circuit' for r in points.values()
                            if r['campaign'] in ('axis_terminal','patchy_terminal')))
        with gzip.open(folder/'joint-screen.csv.gz','rt') as f:
            decisions=list(csv.DictReader(f))
        self.assertTrue(all(r['automatic_selection']=='disabled_MV08' for r in decisions))
        self.assertTrue(all(r['joint_5pct']=='reject_in_screen' for r in decisions
                            if points[r['point_id']]['campaign']=='ideal_planar_roots'))
        unresolved=[r for r in decisions if points[r['point_id']]['evidence']=='incomplete_reference_campaign']
        self.assertEqual(len(unresolved),1)
        self.assertEqual(unresolved[0]['joint_5pct'],'hold_incomplete_or_sensitive')


if __name__=='__main__':
    unittest.main()
