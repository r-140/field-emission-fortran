"""Independent-control design and measured acceptance regression."""
import csv
import gzip
import json
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'viz'),str(ROOT/'scripts')]
from ev06d_independent import configurations,BASE,STUDIES
from ev06d_convergence import load_rows,compare,DEFAULT_TOLERANCES

class TestEV06DIndependent(unittest.TestCase):
    def test_only_one_control_changes(self):
        c=configurations()
        self.assertEqual(len(c),9)
        self.assertEqual(len(c[BASE]),4)
        for cfg,tags in c.items():
            for study,level in tags:
                idx,values=STUDIES[study]
                self.assertIn(cfg[idx],values)
                self.assertTrue(all(cfg[j]==BASE[j] for j in range(len(BASE)) if j!=idx))
                self.assertGreater(level,0)
        self.assertEqual(sum(len(tags) for tags in c.values()),12)

    def test_archived_real_solver_acceptance(self):
        path=ROOT/'experiments/ev06d/independent'
        with gzip.open(path/'raw.csv.gz','rt') as f:
            raw=list(csv.DictReader(f))
        self.assertEqual(len(raw),54)
        self.assertTrue(all(r['status']=='ok' for r in raw))
        self.assertEqual(len({r['commit'] for r in raw}),1)
        self.assertTrue(all(float(r['collected_current_a'])<=float(r['emitted_current_a'])*(1+1e-9) for r in raw))
        data=load_rows(path/'convergence.csv')
        self.assertEqual(len(data),72)
        result=compare(data,DEFAULT_TOLERANCES,{},list(STUDIES))
        self.assertEqual(result['status'],'pass')
        self.assertEqual(len(result['results']),24)
        self.assertEqual(json.loads((path/'runner-report.json').read_text()),result)
        cover=json.loads((path/'acceptance.json').read_text())
        self.assertEqual(cover['complete_studies'],24)
        self.assertEqual(cover['status'],'pass')

    def test_complete_base_matrix(self):
        with (ROOT/'experiments/ev06d/validation/nanogap.csv').open() as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),72)
        self.assertEqual(len({(r['gap_nm'],r['target_na'],r['law']) for r in rows}),72)
        self.assertTrue(all(r['resolution']=='base' and r['status']=='ok' for r in rows))

if __name__=='__main__':unittest.main()
