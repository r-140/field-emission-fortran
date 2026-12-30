"""Regression tests for the matched MV-08B.3 pilot."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from mv08b import BASE, LAWS, read
from mv08b3 import ARCHIVE, CAMPAIGNS, jobs, extra_jobs, legacy_jobs
from mv08b3_report import audit, compare, near_pole, quantities, screens, select


class Design(unittest.TestCase):
    def test_exact_controls_and_one_factor_design(self):
        runs=jobs()+extra_jobs()+legacy_jobs()
        self.assertEqual(len(runs),72)
        self.assertEqual(len({(r['method'],r['run_id']) for r in runs}),len(runs))
        for r in runs:
            self.assertAlmostEqual(r['voltage_v'],79.28545186)
            self.assertEqual(r['gap_nm'],80)
            changed={k for k,v in r['controls'].items() if v!=getattr(BASE,k)}
            if r['study']=='high_combined':
                self.assertEqual(len(changed),8)
            else:
                self.assertEqual(changed,set() if r['study']=='base' else {r['study']})

    def test_shared_identifier_does_not_imply_same_quadrature(self):
        adaptive={r['run_id']:r for r in jobs()+extra_jobs()}
        for old in legacy_jobs():
            new=adaptive[old['run_id']]
            self.assertEqual(new['controls'],old['controls'])
            self.assertNotEqual(new['method'],old['method'])

    def test_fixed_arc_interpolation(self):
        for n in (24,32,64):
            x=(np.arange(n)+.5)/n
            r=dict(poisson_status='ok',poisson_cap_field_profile=json.dumps((12-4*x).tolist()))
            self.assertAlmostEqual(near_pole(r),12-4/32)
        with self.assertRaises(ValueError):
            near_pole(dict(poisson_status='ok',poisson_cap_field_profile='[2,1]'))


class Archive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data={k:read(ARCHIVE/k/'runs.csv') for k in CAMPAIGNS}
        cls.adaptive=cls.data['independent']+cls.data['extended']

    def test_audit_and_profile_closure(self):
        for name,design in CAMPAIGNS.items():
            audit(self.data[name],design())
            self.assertTrue(all(r['status']=='ok' for r in self.data[name]))

    def test_reject_mismatched_metadata_or_profiles(self):
        j=jobs()[0]
        r=select(self.adaptive,run_id=j['run_id'])
        for key,bad in [('voltage_v','80'),('vacuum_v','78'),('method','legacy'),
                        ('mesh','64'),('poisson_collected_na','1'),('phi_ev','5'),
                        ('poisson_spot_rms_nm','10'),('poisson_first_ring_v_nm','9')]:
            with self.subTest(key=key),self.assertRaises(ValueError):
                audit([{**r,key:bad}],[j])
        with self.assertRaises(ValueError):
            audit([r,r],[j])

    def test_every_adjacent_change_counts(self):
        check=screens(self.adaptive)
        self.assertEqual(len(check),len(LAWS)*2*5*5)
        for r in check:
            self.assertEqual(len(r['relative_steps']),3 if r['control']=='groups' else 2)
            self.assertAlmostEqual(r['max_abs_change'],max(map(abs,r['relative_steps'])))
        field=select(check,solver='poisson',law='planar_mg',control='groups',
                     metric='first_ring_v_nm')
        self.assertEqual(field['status'],'outside_screen')
        self.assertGreater(abs(field['relative_steps'][0]),.01)
        self.assertTrue(all(abs(v)<.01 for v in field['relative_steps'][1:]))

    def test_unresolved_cannot_pass(self):
        rows=[r.copy() for r in self.adaptive]
        r=select(rows,law='fn',study='groups',level='refined')
        r.update(status='poisson_unresolved',poisson_status='unconverged')
        result=screens(rows)
        self.assertEqual(sum(c['status']=='missing' for c in result),5)
        self.assertIsNone(near_pole(r))

    def test_two_controls_cannot_be_called_independent(self):
        a=select(self.adaptive,law='energy_resolved',study='base')
        b=select(self.adaptive,law='energy_resolved',study='high_combined')
        with self.assertRaises(ValueError):
            compare(b,a,'mesh=64',('mesh',))

    def test_density_conversion_and_ratio_sign(self):
        a=select(self.adaptive,law='energy_resolved',study='base')
        b=select(self.adaptive,law='energy_resolved',study='mesh',mesh=64)
        q=quantities(a,'poisson')
        self.assertAlmostEqual(q['area_nm2']*q['first_density_a_m2']/1e9/q['current_na'],1.)
        item=select(compare(b,a,'mesh=64',('mesh',)),solver='poisson',metric='current_na')
        self.assertAlmostEqual(item['signed_change'],
                               float(b['poisson_current_na'])/float(a['poisson_current_na'])-1)


if __name__=='__main__':
    unittest.main()
