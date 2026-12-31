"""Live fixed-solver comparisons. Only the repeated Poisson series is timed for speedups."""
import json
import platform
import sys

import numpy as np
import scipy
from mv08b import atomic_json
from mv08b_report import write
from mv09b import Point, NEW, SOLVERS, REFERENCE, CURVED, native, solve
from mv09b_probe import sample_grid

POINTS=(Point(4.,20.,'W_Li',8.),*NEW)
TOLS=(.05,.10,.15)
REPEATED=((REFERENCE,.05),(CURVED,.05),*(('auto',t) for t in TOLS))


def schedule():
    # One direct comparison per input and law on both solvers. Repeat
    # Poisson ER, curved MG and the three selectors with rotated order.
    for trial in range(3):
        for i,point in enumerate(POINTS):
            for solver in SOLVERS:
                if trial and solver=='laplace':
                    continue
                shift=(i+2*trial)%len(REPEATED)
                runs=REPEATED[shift:]+REPEATED[:shift]
                if not trial:
                    runs=(('fn',.05),('planar_mg',.05))+runs
                for law,tol in runs:
                    yield trial,i,point,solver,law,tol


def benchmark(out):
    native(out)
    info=dict(python=sys.version.split()[0],platform=platform.platform(),
              numpy=np.__version__,scipy=scipy.__version__,workers=1)
    (out/'environment.json').write_text(json.dumps(info,indent=2)+'\n')
    write(out/'probes.csv',list(sample_grid()))
    if solve(POINTS[0])['status']!='ok':
        raise RuntimeError('warm-up failed')
    rows=[]
    for trial,i,point,solver,law,tol in schedule():
        row=dict(trial=trial,point_id=i,**solve(point,solver,law,tol))
        rows.append(row)
        atomic_json(out/f'run-{len(rows):03d}.json',row)
        print(len(rows),trial,i,solver,law,tol,row['selected'],row['status'],
              round(row['elapsed_s'],3),flush=True)
    write(out/'runs.csv',rows)
