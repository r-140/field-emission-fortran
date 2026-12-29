"""EV-07J: independent controls, angular conservation and optical leverage."""
from pathlib import Path
import json
import sys
import unittest
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
import ev07j as j
from ev07i import angular_shares, moment, NA_FS_TO_ELECTRONS
from ev07f import azimuth

def expected(campaign):
    return {j.ident(m,c):(m,c) for m,_,_,cc in j.studies(campaign) for c in cc}

class TestEV07J(unittest.TestCase):
    def test_control_plan(self):
        pilot=j.studies('pilot');full=j.studies('full')
        self.assertEqual(len(expected('pilot')),13)
        self.assertTrue(set(expected('pilot'))<=set(expected('full')))
        self.assertEqual({m[2] for m,_,_,_ in full},set(j.LAWS))
        for _,name,kind,cc in full:
            for c in cc:
                self.assertEqual(c.azimuth%c.angular_groups,0)
                self.assertGreaterEqual(c.azimuth,2*c.modes+2)
                self.assertGreater(c.angular_groups,c.modes)
            changing={k for k in j.asdict(cc[0]) if len({getattr(c,k) for c in cc})>1}
            allowed={'surface_azimuth':{'azimuth'},'unmerged_azimuth':{'azimuth','angular_groups'},
                     'charge_harmonics':{'modes'},'angular_only_K72':{'angular_groups'},
                     'group_refinement':{'groups'},'coupled_source':{'groups','azimuth','angular_groups','modes'}}
            self.assertEqual(changing,allowed[name])
            if 'modes' in changing:self.assertEqual(kind,'source_sensitivity')

    def test_unmerged_keeps_discrete_angular_moments(self):
        for k in (24,48,72):
            sh,delta=angular_shares(k,k)
            np.testing.assert_array_equal(sh,np.eye(k))
            a=azimuth(k);q=np.exp(.9*np.cos(2*a)+.3*np.cos(a))
            np.testing.assert_allclose(q@sh,q)
            for m in (1,2,6):self.assertAlmostEqual(moment(q,a,m),moment(q@sh,a,m),places=14)

    def test_archive_and_total_trace(self):
        records=j.archived(expected('pilot'))
        self.assertEqual(len(records),2)
        for record in records.values():
            r=record['row'];points=record['points']
            self.assertTrue(j.verify(r,points,record['history']))
            for t in j.tail_rows(record):
                self.assertGreaterEqual(t['flux_fraction'],0)
                self.assertLessEqual(t['flux_fraction'],1+1e-12)
                self.assertGreaterEqual(t['trace_fraction'],0)
                self.assertLessEqual(t['trace_fraction'],1+1e-12)
                trace=float(r['cov_xx_nm2'])+float(r['cov_yy_nm2'])
                self.assertAlmostEqual(t['trace_fraction'],(t['cov_xx_nm2']+t['cov_yy_nm2'])/trace)
            # Removing one point is an invalid stationary record.
            self.assertFalse(j.verify(r,points[:-1],record['history']))
            self.assertEqual(j.tail_rows(dict(record,points=points[:-1])),[])
            bad=dict(points[0],run_key='wrong')
            self.assertFalse(j.verify(r,[bad,*points[1:]],record['history']))
        report,edges=j.analyze(j.studies('pilot'),records)
        self.assertTrue(all(r['status']=='incomplete' for r in report))
        self.assertEqual(edges,[])

    def test_archived_tail_leverage(self):
        records=j.archived(expected('pilot'))
        record=records[j.ident((5,'pair','energy_resolved'),j.config())]
        t=next(t for t in j.tail_rows(record) if t['tail']=='outermost_group')
        self.assertAlmostEqual(t['flux_fraction'],.0307045452106232)
        self.assertAlmostEqual(t['trace_fraction'],.19747438634732986)
        self.assertGreater(t['leverage'],6)

    def test_checked_in_pilot(self):
        self.check_archive(ROOT/'experiments/ev07j',j.studies('pilot'))

    def test_checked_in_coupled(self):
        plan=[s for s in j.studies('full') if s[0]==(5,'pair','energy_resolved') and s[1]=='coupled_source']
        self.check_archive(ROOT/'experiments/ev07j/coupled',plan)

    def check_archive(self,folder,plan):
        report=json.loads((folder/'summary.json').read_text())
        rows=j.read_rows(folder/'raw.csv')
        records={r['run_key']:dict(row=r,points=[],history=[]) for r in rows}
        for filename,key in [('impacts.csv','points'),('history.csv','history')]:
            for p in j.read_rows(folder/filename):records[p['run_key']][key].append(p)
        self.assertEqual(len(records),report['attempted'])
        self.assertEqual(sum(j.verify(r['row'],r['points'],r['history']) for r in records.values()),report['valid'])
        for record in records.values():
            r=record['row']
            if not j.verify(r,record['points'],record['history']):continue
            charge=sum(float(p['flux_na'])*float(p['flight_fs']) for p in record['points'])*NA_FS_TO_ELECTRONS
            self.assertAlmostEqual(charge/float(r['charge_electrons']),1.,places=10)
            weights=[float(p['flux_na']) for p in record['points']]
            angles=[float(p['angle_rad']) for p in record['points']]
            for m in (1,2):
                self.assertAlmostEqual(moment(weights,angles,m),float(r[f'flux_m{m}']),places=12)
        actual,edges=j.analyze(plan,records)
        saved=j.read_rows(folder/'studies.csv')
        self.assertEqual(len(actual),len(saved))
        for a,b in zip(actual,saved):
            for k in ('study','status','current_status','charge_status','optics_status'):
                self.assertEqual(a[k],b[k])
        self.assertEqual(len(edges),len(j.read_rows(folder/'transitions.csv')))
        self.assertEqual(len({j.ident(m,c) for m,_,_,cc in plan for c in cc}),report['expected'])

if __name__=='__main__':unittest.main()
