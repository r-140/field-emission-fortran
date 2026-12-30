"""Fixed-vacuum curved-law checks and conservative validity screens."""
import csv
import json
from pathlib import Path
import sys
import unittest
from types import SimpleNamespace

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import (BASE,LAWS,STUDIES,CurvedPair,campaign,controls_for,make_job,job_id,source_voltages)
from mv08b_report import (METRICS,comparison_rows,derivative_rows,joined,joint_rows,
                          sensitivity_rows,three_level_rows)
from ev04_barrier import BarrierDomain


def resolved(job,l=1.,p=1.):
    return dict(job,**job['controls'],status='ok',laplace_status='ok',poisson_status='ok',
                **{f'{s}_{m}':v for s,v in [('laplace',l),('poisson',p)] for m in METRICS})


class Design(unittest.TestCase):
    def test_fixed_voltage_independent_controls(self):
        for study,(field,_,_) in STUDIES.items():
            for level in ('coarse','fine'):
                c=controls_for(study,level)
                self.assertEqual([k for k in BASE.__dict__ if getattr(c,k)!=getattr(BASE,k)],[field])
                job=make_job(5,8.,'energy_resolved',c,study=study,level=level)
                self.assertEqual(job['voltage_v'],source_voltages()[5,8.])
        for name in ('pilot','qualification','high','full'):
            jobs=campaign(name)
            self.assertEqual(len(jobs),len({job_id(j) for j in jobs}))

    def test_checkpoint_identity(self):
        j=make_job(5,8.,'curved_mg')
        r=resolved(j)
        r['voltage_v']+=1
        with self.assertRaisesRegex(ValueError,'voltage_v'):
            joined([j],{j['run_id']:r})

    def test_unattempted_is_missing(self):
        j=make_job(5,8.,'energy_resolved')
        row=joined([j],{})[0]
        self.assertEqual(row['status'],'not_attempted')
        _,rows,_=comparison_rows([row])
        self.assertTrue(all(r['signed_error'] is None for r in rows))


class Observables(unittest.TestCase):
    def test_collected_flux_and_radial_moment(self):
        model=CurvedPair.__new__(CurvedPair)
        model.s=SimpleNamespace(area=np.array([2.,3.]))
        out=model.observables(np.array([2.,3.]),np.array([.01]),np.array([2.,3.]),
                              np.array([1.,2.]),np.array([3.,4.]),np.array([6.,5.]))
        self.assertAlmostEqual(out['current_na'],5.01)
        self.assertAlmostEqual(out['collected_na'],5.)
        self.assertAlmostEqual(out['uncovered_fraction'],.01/5.01)
        self.assertAlmostEqual(out['area_nm2'],5.01)
        self.assertAlmostEqual(out['spot_rms_nm'],np.sqrt(14/5))
        with self.assertRaises(BarrierDomain):
            model.observables(np.array([2.,3.]),np.array([.01]),np.array([2.,4.]),
                              np.array([1.,2.]),np.array([3.,4.]),np.array([6.,5.]))


class Screens(unittest.TestCase):
    def test_combined_agreement_is_not_approval(self):
        jobs=[make_job(5,8.,l) for l in LAWS]
        vals={'fn':(1.,.1),'planar_mg':(3.,2.),'curved_mg':(1.2,1.1),'energy_resolved':(2.,1.)}
        rows=[resolved(j,*vals[j['law']]) for j in jobs]
        _,_,gates=comparison_rows(rows)
        gate=next(r for r in gates if r['metric']=='current_na' and r['candidate']=='laplace_fn')
        self.assertEqual(gate['combined_error'],0.)
        self.assertTrue(gate['cancellation_5pct'])
        self.assertEqual(gate['screen_5pct'],'reject_in_screen')
        result=next(r for r in joint_rows(rows,[]) if r['candidate']=='laplace_fn')
        self.assertEqual(result['screen_5pct'],'reject_in_screen')
        self.assertEqual(result['automatic_selection'],'disabled_MV08B')

    def test_matching_currents_missing_derivative(self):
        rows=[resolved(make_job(5,8.,l)) for l in LAWS]
        result=next(r for r in joint_rows(rows,[]) if r['candidate']=='laplace_energy_resolved')
        self.assertEqual(result['screen_5pct'],'incomplete')
        self.assertIn('conductance',result['missing_metrics'])

    def test_three_level_sensitivity(self):
        b=make_job(5,8.,'energy_resolved')
        c=make_job(5,8.,'energy_resolved',controls_for('mesh','coarse'),study='mesh',level='coarse')
        f=make_job(5,8.,'energy_resolved',controls_for('mesh','fine'),study='mesh',level='fine')
        rows=[resolved(b,1.,1.),resolved(c,.98,.98),resolved(f,1.005,1.005)]
        transitions=three_level_rows(rows)
        self.assertTrue(all(r['status']=='within_two_transitions_screen' for r in transitions
                            if r['metric']=='current_na'))
        self.assertTrue(all(r['status']=='above_at_least_one_transition' for r in transitions
                            if r['metric']=='first_ring_v_nm'))
        self.assertTrue(all(r['status']=='incomplete_three_levels'
                            for r in three_level_rows(rows[:2])))
        # Modifying a different control must not be accepted as a mesh study.
        rows[2]['groups']+=1
        with self.assertRaisesRegex(ValueError,'non-independent'):
            sensitivity_rows(rows)

    def test_derivative_two_steps(self):
        rows=[]
        for h in (0.,-.01,.01,-.005,.005):
            j=make_job(5,8.,'curved_mg',offset=h,study='base' if h==0 else 'bias_derivative')
            # Analytic I[nA] = V², exact centered secant dI/dV = V+ + V-.
            rows.append(resolved(j,j['voltage_v']**2,j['voltage_v']**2))
        d=derivative_rows(rows)
        self.assertEqual(len(d),2)
        for row in d:
            self.assertEqual(row['status'],'two_step_sensitivity')
            self.assertAlmostEqual(row['elasticity_fine'],2.,places=10)
            self.assertAlmostEqual(row['conductance_fine_a_v']/(2e-9*row['voltage_v']),np.cosh(.005),places=10)


class ArchivedExperiment(unittest.TestCase):
    def test_pilot_counts_and_legacy_matches(self):
        p=ROOT/'experiments/mv08b/pilot'
        s=json.loads((p/'summary.json').read_text())
        self.assertEqual(s['status_counts'],{'ok':69})
        self.assertEqual(s['two_step_derivatives'],16)
        with (p/'historical-checks.csv').open() as f:
            errors=[abs(float(r['signed_error'])) for r in csv.DictReader(f)]
        self.assertEqual(len(errors),16)
        self.assertLess(max(errors),1e-5)
        with (p/'joint-screen.csv').open() as f:
            self.assertTrue(all(r['automatic_selection']=='disabled_MV08B' for r in csv.DictReader(f)))


    def test_three_level_optical_failure_preserved(self):
        p=ROOT/'experiments/mv08b/qualification'
        s=json.loads((p/'summary.json').read_text())
        self.assertEqual(s['status_counts'],{'ok':24})
        with (p/'three-level.csv').open() as f:
            rows=list(csv.DictReader(f))
        fail=[r for r in rows if r['status']=='above_at_least_one_transition']
        self.assertEqual(len(fail),12)
        self.assertTrue(all(r['metric']=='spot_rms_nm' for r in fail))

    def test_high_timeouts_are_missing_not_zero(self):
        p=ROOT/'experiments/mv08b/high'
        s=json.loads((p/'summary.json').read_text())
        self.assertEqual(s['status_counts'],{'ok':4,'timeout':4})
        with (p/'predictions.csv').open() as f:
            rows=[r for r in csv.DictReader(f) if r['study']=='high_combined']
        self.assertTrue(rows)
        self.assertTrue(all(not r[k] for r in rows for k in r if k.startswith(('laplace_','poisson_'))))


if __name__=='__main__':unittest.main()
