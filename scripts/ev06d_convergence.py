#!/usr/bin/env python3
"""EV-06D independent convergence checks. Python stdlib only.

Input CSV rows are produced by the actual solver, not by this tool.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

STUDIES = ('grid', 'trajectory', 'launch', 'iteration')
METRICS = ('emitted_current_a', 'collected_current_a', 'apex_field_v_m',
           'potential_error', 'charge_error', 'impact_error', 'flight_time_error',
           'continuity_error')
REQUIRED = ('study', 'level', 'model_id', 'commit', 'grid_id', 'trajectory_step',
            'launch_points', 'iteration_tolerance', 'emitted_current_a',
            'collected_current_a', 'apex_field_v_m')
DEFAULT_TOLERANCES = {'emitted_current_a': .05, 'collected_current_a': .05,
                      'apex_field_v_m': .01}


def load_rows(path):
    with open(path, newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        missing = set(REQUIRED) - set(reader.fieldnames or [])
        if missing:
            raise ValueError('Missing CSV columns: ' + ', '.join(sorted(missing)))
        rows = list(reader)
    if not rows:
        raise ValueError('CSV contains no measurements')
    for i, row in enumerate(rows, 2):
        if row['study'] not in STUDIES:
            raise ValueError(f'line {i}: invalid study {row["study"]!r}')
        for name in ('level', 'trajectory_step', 'iteration_tolerance',
                     'emitted_current_a', 'collected_current_a', 'apex_field_v_m'):
            try:
                x = float(row[name])
            except (TypeError, ValueError):
                raise ValueError(f'line {i}: invalid {name}') from None
            if not math.isfinite(x):
                raise ValueError(f'line {i}: nonfinite {name}')
            if name in ('level', 'trajectory_step', 'iteration_tolerance') and x <= 0:
                raise ValueError(f'line {i}: {name} must be positive')
        if int(row['launch_points']) <= 0:
            raise ValueError(f'line {i}: launch_points must be positive')
        for name in METRICS[3:]:
            if row.get(name, '').strip():
                x = float(row[name])
                if not math.isfinite(x):
                    raise ValueError(f'line {i}: nonfinite {name}')
    return rows


def compare(rows, tolerances, floors, required_studies):
    groups = defaultdict(list)
    for row in rows:
        groups[(row['model_id'], row['study'])].append(row)
    results = []
    for (model, study), items in sorted(groups.items()):
        items.sort(key=lambda r: float(r['level']), reverse=True)  # coarse -> fine
        levels = [float(r['level']) for r in items]
        if len(set(levels)) != len(levels):
            raise ValueError(f'{model}/{study}: duplicate refinement levels')
        # Only the parameter associated with the study should vary.
        frozen = {'grid': ('trajectory_step', 'launch_points', 'iteration_tolerance'),
                  'trajectory': ('grid_id', 'launch_points', 'iteration_tolerance'),
                  'launch': ('grid_id', 'trajectory_step', 'iteration_tolerance'),
                  'iteration': ('grid_id', 'trajectory_step', 'launch_points')}[study]
        valid_controls = all(len({r[k] for r in items}) == 1 for k in frozen)
        if study == 'grid':
            valid_controls = valid_controls and len({r['grid_id'] for r in items}) == len(items)
        else:
            control = {'trajectory': 'trajectory_step', 'launch': 'launch_points',
                       'iteration': 'iteration_tolerance'}[study]
            valid_controls = valid_controls and len({r[control] for r in items}) == len(items)
        comparisons = []
        for coarse, fine in zip(items, items[1:]):
            metrics = {}
            for key, tol in tolerances.items():
                if not coarse.get(key, '').strip() or not fine.get(key, '').strip():
                    metrics[key] = {'status': 'missing'}
                    continue
                a, b = float(coarse[key]), float(fine[key])
                denom = max(abs(b), floors.get(key, 0.0))
                if denom == 0:
                    delta = 0.0 if a == b else None
                else:
                    delta = abs(a - b) / denom
                metrics[key] = {'relative_difference': delta, 'tolerance': tol,
                                'status': 'pass' if delta is not None and delta <= tol else 'fail'}
            comparisons.append({'coarse_level': coarse['level'], 'fine_level': fine['level'],
                                'metrics': metrics})
        last = comparisons[-1]['metrics'] if comparisons else {}
        passed = len(items) >= 3 and valid_controls and all(x['status'] == 'pass' for x in last.values())
        results.append({'model_id': model, 'study': study, 'levels': levels,
                        'controls_frozen': valid_controls, 'comparisons': comparisons,
                        'status': 'pass' if passed else 'fail'})
    models = sorted({r['model_id'] for r in rows})
    absent = [{'model_id': model, 'study': study, 'status': 'missing'}
              for model in models for study in required_studies if (model, study) not in groups]
    results.extend(absent)
    return {'status': 'pass' if results and all(r['status'] == 'pass' for r in results) else 'fail',
            'results': results, 'note': 'Checks adjacent differences; not a proof of asymptotic convergence.'}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', required=True, type=Path, help='Measured solver output CSV')
    p.add_argument('--output', required=True, type=Path, help='Machine-readable JSON report')
    p.add_argument('--tolerances', type=Path, help='JSON map of metric -> max relative difference')
    p.add_argument('--floors', type=Path, help='JSON map of metric -> physical normalization floor')
    p.add_argument('--studies', nargs='+', choices=STUDIES, default=list(STUDIES))
    args = p.parse_args()
    try:
        tol = json.loads(args.tolerances.read_text()) if args.tolerances else DEFAULT_TOLERANCES
        floors = json.loads(args.floors.read_text()) if args.floors else {}
        if not tol or any(k not in METRICS or not isinstance(v, (int, float)) or not math.isfinite(v) or v < 0 for k, v in tol.items()):
            raise ValueError('Invalid tolerances')
        if any(k not in METRICS or not isinstance(v, (int, float)) or not math.isfinite(v) or v < 0 for k, v in floors.items()):
            raise ValueError('Invalid floors')
        report = compare(load_rows(args.input), tol, floors, args.studies)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2) + '\n')
        print(f'{report["status"].upper()}: {args.output}')
        return 0 if report['status'] == 'pass' else 1
    except (OSError, ValueError, json.JSONDecodeError) as e:
        p.error(str(e))


if __name__ == '__main__':
    raise SystemExit(main())
