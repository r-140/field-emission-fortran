"""Fresh inputs, disjoint derivative stencils and between-sample maxima."""
from pathlib import Path
import math
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import read
from mv09d_design import HOLDOUT
from mv09e_policy import ORDER, REF, METRICS, Limits
from mv09e_report import label
from mv09e_sweep import CASES as FIRST
from mv09f_report import G_LIMITS
from mv09f_sweep import support
from mv09g_sweep import CASES as PRIOR
from mv09h_sweep import ARCHIVE, CASES, ENDS, CENTERS, INTERLEAVED, PLANS
from mv09h_report import (analyze, controls_for, decide, evidence, mismatch_bands, peaks,
                          pilot_choices, prepare, summarize)


class DesignTest(unittest.TestCase):
    def test_new_shapes_and_unchanged_eligibility(self):
        points=list(HOLDOUT.values())+[p for group in (FIRST,PRIOR) for p,_,_ in group.values()]
        old={(p.radius_nm,p.gap_nm) for p in points}
        self.assertEqual(len(CASES),4)
        for p,_,_ in CASES.values():
            self.assertNotIn((p.radius_nm,p.gap_nm),old)
            self.assertFalse(p.eligible())
            for law,_ in ORDER:
                self.assertFalse(p.case(law).eligible())

    def test_no_shared_currents_at_half_steps(self):
        self.assertEqual(PLANS['ends'],(-4,4))
        self.assertEqual(len(INTERLEAVED),8)
        self.assertEqual(len(CENTERS),17)
        self.assertEqual(len(support(ENDS)),10)
        self.assertEqual(len(support(PLANS['center_high'])),9)
        self.assertEqual(len(support(CENTERS)),25)
        self.assertTrue(set(support(ENDS)).isdisjoint(support(INTERLEAVED)))
        self.assertTrue(set(support(PLANS['center_high'])).isdisjoint(support(INTERLEAVED)))

    def test_hidden_peak_and_tie(self):
        x=dict.fromkeys(CENTERS,.01)
        self.assertEqual(peaks(x)['excess'],0.)
        x[.5]=.017
        x[1]=.02
        result=peaks(x)
        self.assertEqual(result['interior_step'],1)
        self.assertAlmostEqual(result['excess'],.01)
        self.assertAlmostEqual(result['independent_excess'],.007)
        x[1]=math.nan
        with self.assertRaises(ValueError):
            peaks(x)
        del x[1]
        with self.assertRaises(ValueError):
            peaks(x)

    def test_subgrid_threshold_band(self):
        # A peak narrower in budget than the 0.25 pp sensitivity steps.
        full={(key,j):dict.fromkeys(METRICS,0.) for j in CENTERS for key in ORDER}
        for j in CENTERS:
            full[ORDER[0],j]['g']=.051
        full[ORDER[0],.5]['g']=.0514
        checks={k:v for k,v in full.items() if k[1] in ENDS}
        prepared={'ends':(checks,None,None),'dense':(full,None,None)}
        bands=list(mismatch_bands('synthetic','ends',prepared,.05))
        self.assertEqual(len(bands),1)
        self.assertAlmostEqual(bands[0]['width_pp'],.04)
        self.assertEqual(decide('ends',checks,Limits(.05,.051)),ORDER[0])
        self.assertEqual(decide('dense',full,Limits(.05,.051)),ORDER[1])
        self.assertEqual(decide('dense',full,Limits(.05,.0514)),ORDER[0])
        with self.assertRaises(ValueError):
            decide('ends',full,Limits(.05))


class ArchiveTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base=read(ARCHIVE/'stencils.csv')
        cls.control=read(ARCHIVE/'controls.csv')
        cls.main,cls.stress,cls.diag,cls.extrema,cls.bands=analyze(cls.base,cls.control)

    def test_archive_shape(self):
        self.assertEqual(len(self.base),400)
        self.assertEqual(len(self.control),84)
        self.assertEqual(len(self.diag),len(CASES)*len(ORDER)*len(CENTERS))
        self.assertEqual(len(self.extrema),len(CASES)*len(ORDER)*len(METRICS)*3)
        self.assertEqual(len(self.stress),len(CASES)*len(PLANS)*len(G_LIMITS))

    def test_pilot_uses_only_endpoints(self):
        partial=[r for r in self.base if float(r['step']) in support(ENDS)]
        self.assertEqual(len(partial),160)
        for result in pilot_choices(partial):
            trial=next(r for r in self.main if r['plan']=='ends' and r['study']==result['study'])
            self.assertEqual(result['selected'],trial['selected'])
            self.assertEqual(trial['reference_solves'],20)
        with self.assertRaises(ValueError):
            pilot_choices(self.base)
        with self.assertRaises(ValueError):
            pilot_choices(partial[1:])

    def test_invalid_archive(self):
        with self.assertRaises(ValueError):
            analyze(self.base[:-1],self.control)
        with self.assertRaises(ValueError):
            analyze(self.base,self.control[:-1])
        for k in ('mesh','segments','charge_residual','tolerance','voltage_v','phi_ev'):
            with self.subTest(k=k),self.assertRaises(ValueError):
                bad=[dict(self.control[0],**{k:'nan'})]+self.control[1:]
                controls_for(bad[0]['study'],bad)
        name=next(iter(CASES))
        block=evidence(self.base,name,'ends')
        with self.assertRaises(ValueError):
            prepare(name,'ends',block[:-1]+block[:1])

    def test_extrema_match_direct_errors(self):
        for r in self.extrema:
            if r['kind']!='error':
                continue
            block=[v for v in self.diag if v['study']==r['study'] and v['branch']==r['branch']]
            k=r['metric']
            direct={v['step']:abs(v['standard_'+k]/v['reference_'+k]-1) for v in block}
            self.assertAlmostEqual(r['maximum'],max(direct.values()))
            self.assertAlmostEqual(r['endpoint_max'],max(direct[j] for j in ENDS))

    def test_threshold_intervals_cover_sweep(self):
        for row in self.stress:
            if row['g_limit']==max(G_LIMITS):
                continue
            matches=[b for b in self.bands if row['plan']==b['plan'] and
                     row['study']==b['study'] and b['g_min_inclusive']<=row['g_limit']<b['g_max_exclusive']]
            self.assertEqual(len(matches),int(row['selected']!=row['dense']))

    def test_denominators_and_cost(self):
        totals=summarize(self.main,self.stress,self.bands)
        for plan,count in [('high',10),('center_high',18),('ends',20),('dense',50)]:
            group=totals[plan]
            self.assertEqual(group['reference_solves'],count)
            self.assertEqual(group['sensitivity']['total'],228)
            self.assertGreater(group['estimated_seconds'],0.)
            self.assertLessEqual(group['independent_misses'],group['sensitivity']['screen_misses'])
        self.assertEqual(totals['dense']['sensitivity']['changed_vs_dense'],0)
        self.assertEqual(totals['dense']['sensitivity']['screen_misses'],0)

    def test_mesh_persistence_uses_the_same_voltage(self):
        for row in self.extrema:
            if row['kind']=='score':
                self.assertIsNone(row['also_above_on_other_mesh'])
                continue
            data=[r for r in self.diag if r['study']==row['study'] and r['branch']==row['branch']]
            other='fine_error' if row['kind']=='error' else 'error'
            y={d['step']:abs(d[other+'_'+row['metric']]) for d in data}
            self.assertEqual(row['also_above_on_other_mesh'],
                             row['excess']>0 and y[row['peak_step']]>max(y[j] for j in ENDS))

    def test_endpoint_results(self):
        totals=summarize(self.main,self.stress,self.bands)
        endpoints=totals['ends']['sensitivity']
        self.assertEqual(endpoints['unresolved'],10)
        for key in ('changed_vs_dense','screen_misses','tight_failures'):
            self.assertEqual(endpoints[key],0)
        self.assertFalse(any(b['plan']=='ends' for b in self.bands))
        self.assertEqual(totals['center_high']['sensitivity']['screen_misses'],1)
        self.assertTrue(any(r['kind']=='error' and r['independent_excess']>0
                            and r['also_above_on_other_mesh'] for r in self.extrema))
