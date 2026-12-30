"""Independent-control plans, strict archive identities and numerical gates."""
from dataclasses import replace
from pathlib import Path
import copy
import sys
import unittest
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'viz'),str(ROOT/'scripts')]
import ev07l as l
from ev07k import key
from ev07h import ident, read_rows


class EV07LTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan=l.studies('pilot')
        cls.expected=l.expected_jobs(cls.plan)
        archive=ROOT/'experiments'
        cls.records=l.archived(dict(cls.expected,**l.controls_for_comparison(cls.expected)),
                 (archive/'ev07k',archive/'ev07k/refinement',archive/'ev07j',archive/'ev07j/coupled'))

    def test_plan_independent_and_coupled(self):
        plan={name:cc for _,name,_,cc in self.plan}
        meridian=plan['meridian_unmerged'];angular=plan['azimuth_unmerged']
        joint=plan['coupled_unmerged']
        self.assertEqual(len(self.expected),13)
        self.assertEqual([x.groups for x in meridian],[4,6,8])
        self.assertEqual({x.azimuth for x in meridian},{24})
        self.assertEqual({x.groups for x in angular},{4})
        self.assertEqual([x.azimuth for x in angular],[24,36,48])
        self.assertEqual([x.angular_groups for x in joint],[24,36,48])
        for _,name,_,cc in self.plan:
            self.assertEqual({x.modes for x in cc},{6})
            for c in cc:
                self.assertEqual(replace(c,groups=4,azimuth=24,angular_groups=12),l.BASE)
        self.assertEqual({m for _,_,m,_ in l.studies('full')},set(l.METHODS))
        self.assertEqual({model[2] for model,_,_,_ in l.studies('full')},set(l.LAWS))

    def test_archive_rejects_mismatched_metadata(self):
        c=l.config(4,24,12);k=key(l.PRIMARY,c,'moment')
        r=self.records[k]
        self.assertTrue(l.valid_record(r,l.PRIMARY,c,'moment'))
        wrong=copy.deepcopy(r);wrong['points'][0]['modes']=8
        self.assertFalse(l.valid_record(wrong,l.PRIMARY,c,'moment'))
        wrong=copy.deepcopy(r);wrong['row']['moment_residual_2']=1e-5
        self.assertFalse(l.valid_record(wrong,l.PRIMARY,c,'moment'))
        wrong=copy.deepcopy(r);wrong['points'][0]['flight_fs']=2e9
        self.assertFalse(l.valid_record(wrong,l.PRIMARY,c,'moment'))
        self.assertFalse(l.valid_record(r,l.PRIMARY,l.config(4),'moment'))

    def test_archive_gate_incomplete_not_pass(self):
        s,e=l.analyze(self.plan,self.records)
        merged=next(x for x in s if x['study']=='merged_meridian')
        self.assertEqual(merged['status'],'pass')
        self.assertEqual(len(e),2)
        others=[x for x in s if x['study']!='merged_meridian']
        self.assertTrue(all(x['status']=='incomplete' for x in others))
        invalid=copy.deepcopy(self.records)
        k=key(l.PRIMARY,l.config(6,24,12),'moment')
        invalid[k]['row']['status']='failed'
        s,_=l.analyze(self.plan,invalid)
        self.assertEqual(next(x for x in s if x['study']=='merged_meridian')['status'],'invalid')

    def test_last_block_both_nodes(self):
        c=l.config(6,24,12);r=self.records[key(l.LONG,c,'moment')]
        rows={x['tail']:x for x in l.all_tail_rows(r)}
        p=r['points'];q=np.array([float(x['flux_na']) for x in p]);w=q/q.sum()
        m=np.array([int(x['group'])>=c.groups-2 for x in p])
        self.assertAlmostEqual(rows['outermost_two_node_block']['flux_fraction'],w[m].sum())
        self.assertGreater(rows['outermost_two_node_block']['flux_fraction'],rows['outermost_group']['flux_fraction'])
        self.assertGreaterEqual(rows['outermost_two_node_block']['trace_fraction'],rows['outermost_group']['trace_fraction'])

    def test_saved_pilot(self):
        folder=ROOT/'experiments/ev07l'
        if not (folder/'raw.csv').exists():
            self.skipTest('pilot archive not yet available')
        records=l.archived(dict(self.expected,**l.controls_for_comparison(self.expected)),(folder,))
        summary=__import__('json').loads((folder/'summary.json').read_text())
        self.assertEqual(sum(l.valid_record(records.get(k),*v) for k,v in self.expected.items()),summary['valid'])
        report,edges=l.analyze(self.plan,records)
        saved=read_rows(folder/'studies.csv')
        self.assertEqual([x['status'] for x in report],[x['status'] for x in saved])
        self.assertTrue(all(x['resolved']==int(y['resolved']) for x,y in zip(report,saved)))
        self.assertEqual(len(edges),len(read_rows(folder/'transitions.csv')))

if __name__=='__main__':unittest.main()
