"""Independent-control plan, archive validation and convergence gate."""
import csv
from dataclasses import asdict,replace
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
import ev07h as h

class TestEV07H(unittest.TestCase):
    def setUp(self):
        self.model=(80,'single','energy_resolved')
        self.rows=h.archive_rows()
        self.r=self.rows[h.ident(self.model,h.BASE)]

    def test_independent_plan(self):
        for name,levels in h.STUDIES.items():
            cs=h.configs(name)
            self.assertEqual(len(set(cs)),3)
            self.assertIn(h.BASE,cs)
            self.assertEqual([getattr(c,name) for c in cs],list(levels))
            for c in cs:
                self.assertEqual({k:v for k,v in asdict(c).items() if k!=name},
                                 {k:v for k,v in asdict(h.BASE).items() if k!=name})
                self.assertGreater(c.angular_groups,c.modes)
                self.assertEqual(c.azimuth%c.angular_groups,0)
                self.assertGreaterEqual(c.azimuth,2*c.modes+2)
        self.assertEqual(len(h.expected_jobs(h.campaign('pilot'))),26)
        self.assertEqual(len(h.expected_jobs(h.campaign('full'))),12*21)

    def test_archived_data_exact_controls(self):
        for c in (h.BASE,replace(h.BASE,groups=6),replace(h.BASE,modes=10)):
            r=self.rows[h.ident(self.model,c)]
            self.assertTrue(h.check_row(r))
            self.assertEqual(h.model_config(r),c)
            self.assertAlmostEqual(float(r['terminal_v']),float(h.preceding()[80,64,10,'energy_resolved']['terminal_v']))
        self.assertLess(h.difference(self.r,self.rows[h.ident(self.model,replace(h.BASE,groups=6))])['current_score'],1.)
        self.assertGreater(h.difference(self.r,self.rows[h.ident(self.model,replace(h.BASE,groups=6))])['optics_score'],1.)

    def test_flux_weighted_covariance(self):
        a=np.array([[-2,0],[2,0],[0,-1],[0,1]],float)
        d=h.footprint(a,[1,1,1,1])
        self.assertEqual(d['centroid_x_nm'],0.)
        self.assertEqual(d['cov_xx_nm2'],2.)
        self.assertEqual(d['cov_yy_nm2'],.5)
        self.assertEqual(d['cov_xy_nm2'],0.)
        self.assertEqual(d['footprint_axis_ratio'],2.)
        b=h.footprint(a+[3,-2],[2,2,2,2])
        self.assertAlmostEqual(b['centroid_x_nm'],3.)
        self.assertAlmostEqual(b['centroid_y_nm'],-2.)
        self.assertEqual(b['footprint_axis_ratio'],2.)
        with self.assertRaises(ValueError):h.footprint(a,[0,0,0,0])

    def test_missing_and_failed_dont_pass(self):
        p={self.model:('groups',)}
        r={h.ident(self.model,h.BASE):self.r}
        s,e=h.analyze(p,r)
        self.assertEqual((s[0]['status'],s[0]['resolved']),('incomplete',1))
        self.assertFalse(e)
        for c in h.configs('groups'):
            k=h.ident(self.model,c)
            r[k]=dict(self.r,**asdict(c),status='solver_error')
        s,e=h.analyze(p,r)
        self.assertEqual(s[0]['status'],'invalid')
        self.assertEqual(s[0]['resolved'],0)
        self.assertFalse(e)
        for k in ('poisson_na','energy_error_v','charge_residual','cov_xx_nm2'):
            self.assertFalse(h.check_row(dict(self.r,**{k:'nan'})))

    def test_separate_current_and_optics(self):
        p={self.model:('groups',)}
        rows={}
        for i,c in enumerate(h.configs('groups')):
            r=dict(self.r,**asdict(c))
            # Identical current, visibly drifting footprint centroid.
            r['centroid_x_nm']=float(self.r['centroid_x_nm'])+i*2
            rows[h.ident(self.model,c)]=r
        s,e=h.analyze(p,rows)
        self.assertEqual(s[0]['current_status'],'pass')
        self.assertEqual(s[0]['charge_status'],'pass')
        self.assertEqual(s[0]['optics_status'],'fail')
        self.assertEqual(s[0]['status'],'fail')
        self.assertEqual(len(e),2)

    def test_all_stable_pass(self):
        for name in h.STUDIES:
            rows={h.ident(self.model,c):dict(self.r,**asdict(c),position_residual_nm=0.,
                       charge_residual=0.,current_residual=0.,flight_residual=0.) for c in h.configs(name)}
            s,e=h.analyze({self.model:(name,)},rows)
            self.assertEqual(s[0]['status'],'pass')

    def test_source_sensitivity_requires_both_edges(self):
        p={self.model:('soft_nm',)}
        rows={}
        for i,c in enumerate(h.configs('soft_nm')):
            r=dict(self.r,**asdict(c),position_residual_nm=0.)
            if i==0:r['centroid_x_nm']=float(r['centroid_x_nm'])+4
            rows[h.ident(self.model,c)]=r
        s,e=h.analyze(p,rows)
        self.assertEqual(s[0]['optics_status'],'fail')
        self.assertTrue(e[-1]['optics_pass'])

    def test_archived_pilot_summary(self):
        p=ROOT/'experiments/ev07h'
        raw=h.read_rows(p/'raw.csv')
        rows={r['run_key']:r for r in raw}
        self.assertEqual(len(raw),len(rows))
        want={h.ident(m,c) for m,c in h.expected_jobs(h.campaign('pilot'))}
        self.assertEqual(set(rows),want)
        self.assertTrue(all(h.check_row(r) for r in rows.values()))
        self.assertEqual(sum(r['provenance']=='EV-07H:recomputed' for r in rows.values()),22)
        s,e=h.analyze(h.campaign('pilot'),rows)
        with tempfile.TemporaryDirectory() as d:
            rep=h.export(Path(d),h.campaign('pilot'),rows,'test')
        result=json.loads((p/'acceptance.json').read_text())
        for k in ('status','expected_configurations','saved_configurations','valid_configurations',
                  'expected_studies','complete_studies','counts'):
            self.assertEqual(result[k],rep[k])
        self.assertEqual(len(s),12)
        self.assertEqual(rep['complete_studies'],12)
        self.assertEqual(rep['counts']['current_status']['pass'],12)
        self.assertEqual(rep['status'],'fail')
        self.assertEqual(len(e),sum(1 for _ in h.read_rows(p/'transitions.csv')))

if __name__=='__main__':unittest.main()
