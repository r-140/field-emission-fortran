import csv
import tempfile
import unittest
from pathlib import Path
from importlib.machinery import SourceFileLoader

mod = SourceFileLoader('ev06', str(Path(__file__).resolve().parents[1] / 'scripts/ev06d_convergence.py')).load_module()


class ConvergenceTest(unittest.TestCase):
    def make_rows(self, study='grid', currents=(1.0, 1.01, 1.012)):
        rows = []
        for i, current in enumerate(currents):
            rows.append(dict(study=study, level=str(1 / 2**i), model_id='EV-06D',
                             commit='abc', grid_id=f'g{i}' if study == 'grid' else 'g0',
                             trajectory_step=str(1 / 2**i) if study == 'trajectory' else '0.1',
                             launch_points=str(100 * 2**i) if study == 'launch' else '100',
                             iteration_tolerance=str(1e-4 / 2**i) if study == 'iteration' else '0.0001',
                             emitted_current_a=str(current), collected_current_a=str(current),
                             apex_field_v_m='100'))
        return rows

    def test_pass(self):
        report = mod.compare(self.make_rows(), mod.DEFAULT_TOLERANCES, {}, ['grid'])
        self.assertEqual(report['status'], 'pass')

    def test_missing_study(self):
        report = mod.compare(self.make_rows(), mod.DEFAULT_TOLERANCES, {}, ['grid', 'trajectory'])
        self.assertEqual(report['status'], 'fail')

    def test_large_change(self):
        report = mod.compare(self.make_rows(currents=(1, 1.1, 2)), mod.DEFAULT_TOLERANCES, {}, ['grid'])
        self.assertEqual(report['status'], 'fail')

    def test_controls_not_frozen(self):
        rows = self.make_rows()
        rows[1]['trajectory_step'] = '0.01'
        self.assertEqual(mod.compare(rows, mod.DEFAULT_TOLERANCES, {}, ['grid'])['status'], 'fail')

    def test_load_csv(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / 'data.csv'
            rows = self.make_rows()
            with path.open('w', newline='') as f:
                writer = csv.DictWriter(f, fieldnames=rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)
            self.assertEqual(len(mod.load_rows(path)), 3)


if __name__ == '__main__':
    unittest.main()
