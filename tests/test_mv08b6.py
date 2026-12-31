"""Regression tests for the MV-08B.6 transfer experiment."""
from collections import Counter
import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b6 import (ARCHIVE, BASE, LAWS, LIMIT, TransferPair, design, job, read,
                    refine_cases)
from mv08b6_report import (PRIOR, audit, classify, contrasts, decision,
                           frozen_models, scores, sensitivity, validate)


class TransferTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=read(ARCHIVE/'runs.csv')
        cls.fine=read(ARCHIVE/'refinements.csv')
        cls.prior=read(PRIOR/'runs.csv')
        cls.models=frozen_models(cls.prior)
        cls.data=[decision(r,cls.models) for r in cls.rows]

    def test_matched_design(self):
        cases=list(design())
        self.assertEqual(len(set(cases)),29)
        self.assertEqual(Counter(c[0] for c in cases),
                         dict(anchor=1,factorial=16,interior=8,stress=4))
        for c in cases:
            self.assertEqual(len({job(c,l)['voltage_v'] for l in LAWS}),1)
            self.assertEqual(job(c,'fn','fine')['voltage_v'],job(c,'fn')['voltage_v'])

    def test_archive_and_anchor(self):
        audit(self.rows,self.fine,self.prior)
        self.assertEqual(len(self.rows),116)
        self.assertTrue(all(r['status']=='ok' for r in self.rows+self.fine))

    def test_corrupt_pair(self):
        j=job(next(design()),'fn')
        r=next(r for r in self.rows if r['run_id']==j['run_id'])
        for key,value in [('voltage_v',2.),('phi_ev',2.),('probe_laplace_na',0.),
                          ('probe_current_na',math.nan),('charge_residual',.002)]:
            with self.subTest(key=key),self.assertRaises(ValueError):
                validate([{**r,key:value}],[j])
        with self.assertRaises(ValueError):
            validate([r,r],[j])

    def test_boundary_and_unknown(self):
        self.assertEqual(classify(1.05-1,.05,LIMIT),'true_accept')
        self.assertEqual(classify(-.051,.049,LIMIT),'false_accept')
        self.assertEqual(classify(.049,.051,LIMIT),'false_reject')
        self.assertEqual(classify(.06,.06,LIMIT),'true_reject')
        self.assertEqual(classify(.04,None,LIMIT),'abstain')
        self.assertEqual(classify(None,.01,LIMIT),'unresolved')

    def test_probe_is_independent_of_closed_current(self):
        r=self.rows[0]
        changed=decision({**r,'poisson_current_na':float(r['laplace_current_na'])/2},self.models)
        self.assertNotEqual(changed['actual_excess'],self.data[0]['actual_excess'])
        for k in ('probe_excess','radius_excess'):
            self.assertEqual(changed[k],self.data[0][k])

    def test_live_vacuum_probe(self):
        # Exercise the actual probe at a different gap, radius and work function.
        r=next(r for r in self.rows if r['study']=='interior' and r['law']=='curved_mg')
        m=TransferPair(float(r['radius_nm']),float(r['gap_nm']),r['metal'],BASE)
        with patch.object(m,'solve',side_effect=AssertionError('used closed solver')):
            q=m.first_update(r['law'],float(r['voltage_v']))
        for k in ('probe_current_na','probe_charge_electrons','probe_first_ring_v_nm'):
            np.testing.assert_allclose(q[k],float(r[k]),rtol=1e-6,atol=0)

    def test_abstain_never_counts_as_accept(self):
        r=decision({**self.rows[0],'probe_status':'invalid'},self.models)
        self.assertEqual(r['guarded'],'abstain')
        r=decision({**self.rows[0],'status':'failed'},self.models)
        self.assertEqual(r['one_step'],'unresolved')

    def test_anchor_excluded_and_all_outcomes_counted(self):
        overall=list(scores(self.data))[:3]
        for r in overall:
            self.assertEqual(r['pairs'],112)
            self.assertEqual(sum(r[k] for k in ('true_accept','false_accept','true_reject',
                             'false_reject','abstain','unresolved')),112)
        self.assertGreater(overall[0]['false_accept'],0)
        self.assertEqual(overall[1]['false_accept'],0)
        self.assertLessEqual(overall[2]['true_accept'],overall[1]['true_accept'])

    def test_matched_contrasts(self):
        rows=list(contrasts(self.data))
        self.assertEqual(len(rows),16)
        self.assertTrue(all(r['matched']==8 for r in rows))
        r=next(r for r in rows if r['law']=='energy_resolved' and r['axis']=='phi_ev')
        self.assertLess(r['max_delta'],0)

    def test_repeats_are_separate(self):
        repeats=list(refine_cases(self.rows))
        self.assertEqual(len(repeats),len(self.fine))
        data=list(sensitivity(self.data,[decision(r,self.models) for r in self.fine]))
        counts=Counter(r['level'] for r in data)
        self.assertEqual(set(counts),{'fine','soft06','soft16'})
        self.assertEqual(len(set(counts.values())),1)
        self.assertTrue(all(r['direct_flip'] is not None for r in data))


if __name__=='__main__':
    unittest.main()
