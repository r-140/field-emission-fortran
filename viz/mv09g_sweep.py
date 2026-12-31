"""Frozen transfer study. No model parameters are chosen from the held-out results."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace

from mv08b import ROOT, atomic_json
from mv08b_report import write
from mv09a import native
from mv09b import Point, REFERENCE
from mv09e_sweep import LEVELS, forced
from mv09f_sweep import support

ARCHIVE=ROOT/'experiments/mv09g'
OUT=ROOT/'build/mv09g'
H=.012
# Fresh (radius nm, gap nm, material, nominal first-ring field V/nm).
# Uniform work functions and a fixed H/R=400 follow MV-09D.
CASES={
    'long_W_Li':(Point(5.90,38.5,'W_Li',8.36),H,.15),
    'short_Ni':(Point(3.45,12.5,'Ni',7.78),H,.10),
    'long_Cu':(Point(4.95,31.5,'Cu',7.88),H,.15),
    'short_Mo':(Point(3.15,11.5,'Mo',8.32),H,.05),
}
CENTERS=tuple(range(-4,5))
PILOT=(0,4)
TIGHT=replace(LEVELS['fine'],mesh=64,groups=10,segments=16,tolerance=5e-6,
              rtol=3e-8,max_step=.08)
# Same physical bias, half the finite-difference step.
TIGHT_CASES={n:(p,h/2,t) for n,(p,h,t) in CASES.items()}
TIGHT_CENTERS=tuple(2*j for j in CENTERS)
TIGHT_GRID=support(TIGHT_CENTERS)


def compute(name,level,grid):
    if level=='tight':
        return forced(name,level,grid,cases=TIGHT_CASES,levels={'tight':TIGHT},laws=(REFERENCE,))
    return forced(name,level,grid,cases=CASES)


def sweep(out,workers,pilot=False):
    native(out)
    # Split long batches across workers. Every solve starts from a vacuum
    # source at its own voltage. No tighter result seeds either pilot mesh.
    tasks=[]
    levels=('fine','standard') if pilot else ('fine','tight','standard')
    for level in levels:
        for name in CASES:
            grid=TIGHT_GRID if level=='tight' else support(PILOT if pilot else CENTERS)
            chunks=3 if name=='long_W_Li' else 2
            for i in reversed(range(chunks)):
                tasks.append((name,level,grid[i::chunks]))
    data=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs={pool.submit(compute,*task):i for i,task in enumerate(tasks)}
        for job in as_completed(jobs):
            i=jobs[job]
            rows=job.result()
            atomic_json(out/f'block_{i:02}.json',rows)
            data.extend(rows)
            print(i,tasks[i],'ok',flush=True)
    if pilot:
        from mv09g_report import sparse_selection, label
        write(out/'pilot.csv',data)
        rows=[dict(study=name,selected=label(sparse_selection(name,
              [r for r in data if r['study']==name]))) for name in CASES]
        write(out/'choices.csv',rows)
        for r in rows:
            print(r['study'],r['selected'])
        return
    for filename,tight in [('stencils',False),('controls',True)]:
        rows=[r for r in data if (r['level']=='tight')==tight]
        write(out/(filename+'.csv'),sorted(rows,key=lambda r:(r['study'],r['level'],r['step'],r['law'])))
