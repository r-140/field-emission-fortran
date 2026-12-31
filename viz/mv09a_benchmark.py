"""Serial rotating-order benchmark of live MV-09A decisions."""
import json
import platform
import sys

import numpy as np
import scipy
from mv08b import LAWS, atomic_json
from mv08b_report import write
from mv09a import Case, EXTENSION, MODES, solve, native


def cases():
    for law in LAWS:
        yield 'anchor',Case(4.,20.,'W_Li',8.,law)
    yield 'boundary',Case(3.,10.,'W_Li',9.,'energy_resolved')
    yield 'boundary',Case(3.5,40.,'Pt',12.,'curved_mg')
    yield 'boundary',Case(3.,40.,'W_Li',7.,'planar_mg')
    for c in EXTENSION:
        yield 'transfer',c
    yield 'outside_grid',Case(4.5,25.,'Mo',8.2,'fn')


def schedule():
    # A balanced cyclic order makes each mode first, middle and last once.
    for trial in range(3):
        for i,(block,c) in enumerate(cases()):
            for slot in range(3):
                yield trial,i,block,c,slot,MODES[(trial+i+slot)%3]


def benchmark(out):
    native(out)
    info=dict(python=sys.version.split()[0],platform=platform.platform(),numpy=np.__version__,
              scipy=scipy.__version__,repetitions=3,workers=1)
    (out/'environment.json').write_text(json.dumps(info,indent=2)+'\n')
    # Exclude compilation, imports and one warm-up per mode.
    for mode in MODES:
        if solve(Case(4.,20.,'W_Li',8.,'fn'),mode)['status']!='ok':
            raise RuntimeError('warm-up failed')
    rows=[]
    for trial,i,block,case,slot,mode in schedule():
        row=dict(trial=trial,case_id=i,block=block,slot=slot,**solve(case,mode))
        rows.append(row)
        atomic_json(out/f'trial-{trial}-{i}-{mode}.json',row)
        print(len(rows),i,mode,row['status'],row['reason'],round(row['elapsed_s'],3),flush=True)
    write(out/'runs.csv',rows)
