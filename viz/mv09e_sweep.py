"""Fixed-voltage interval study. The trial selector never sees forced currents."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, replace
import math
from time import perf_counter

from mv08b import ROOT, atomic_json
from mv08b_report import write
from mv08b6 import ASPECT, voltage
from mv09a import native
from mv09b import Point
from mv09c import solve
from mv09d_design import LAWS_TESTED, TrialPair, TrialPoint
from mv09d_sweep import LEVELS

OUT=ROOT/'build/mv09e'
ARCHIVE=ROOT/'experiments/mv09e'
# First two runs revisit the MV-09D transitions. Four new combinations
# use the same material assumptions, with a wider voltage interval.
# Values are (center, log voltage increment, pointwise current budget).
CASES={
    'W_edge':(Point(4.1,24.,'W',8.315),.0025,.05),
    'Pt_edge':(Point(4.25,22.,'Pt',9.355),.0025,.10),
    'Mo':(Point(3.65,33.,'Mo',8.48),.01,.05),
    'Cu':(Point(5.15,27.,'Cu',7.54),.01,.15),
    'Ni':(Point(4.35,19.,'Ni',7.86),.01,.10),
    'W_Li':(Point(5.45,35.,'W_Li',8.55),.01,.15),
}
CENTERS=tuple(range(-2,3))
GRID=tuple(range(-4,5))
PILOT=(-2,0,2)


def point(name,j):
    p,h,_=CASES[name]
    return replace(p,field_v_nm=p.field_v_nm*math.exp(j*h))


def automatic(name):
    rows=[]
    for j in GRID:
        q=TrialPoint(**asdict(point(name,j)))
        r=solve(q,tolerance=CASES[name][2],model_factory=TrialPair)
        if r['status']!='ok':
            raise ValueError(f'failed trial {name}/{j}: {r["status"]}')
        rows.append(dict(study=name,step=j,**r))
    return rows


class TimedPair(TrialPair):
    def solve(self,*args,**kwargs):
        start=perf_counter()
        try:
            return super().solve(*args,**kwargs)
        finally:
            self.closure_s+=perf_counter()-start


def forced(name,level,grid=GRID,*,cases=CASES,levels=LEVELS,laws=LAWS_TESTED):
    p,h,_=cases[name]
    control=levels[level]
    v0=voltage(p.radius_nm,p.gap_nm,p.field_v_nm)
    start=perf_counter()
    model=TimedPair(p.radius_nm,p.gap_nm,p.metal,control)
    setup=perf_counter()-start
    rows=[]
    for j in grid:
        for law in laws:
            job=dict(run_id=f'{name}_{level}_{j}_{law}',study=name,level=level,step=j,
                     law=law,method='gauss',controls=asdict(control),gap_nm=p.gap_nm,
                     nominal_first_ring_v_nm=p.field_v_nm*math.exp(j*h),
                     voltage_v=v0*math.exp(j*h),bias_log_offset=j*h,metal=p.metal)
            model.moment_error=model.closure_s=0.
            start=perf_counter()
            r=model.paired_full(job)
            elapsed=perf_counter()-start
            if r['status']!='ok':
                raise ValueError(f"{job['run_id']} unresolved: {r['status']}")
            r.update(radius_nm=p.radius_nm,height_nm=ASPECT*p.radius_nm,phi_ev=model.phi,
                     max_moment_residual=model.moment_error,pair_s=elapsed,
                     closure_s=model.closure_s,setup_s=setup)
            rows.append({k:v for k,v in r.items() if not isinstance(v,list)})
    return rows


def sweep(out,workers):
    native(out)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs={pool.submit(automatic,n):n+'_trial' for n in CASES}
        jobs.update({pool.submit(forced,n,l):n+'_'+l for l in ('fine','standard') for n in CASES})
        saved={}
        for job in as_completed(jobs):
            key=jobs[job]
            saved[key]=job.result()
            atomic_json(out/(key+'.json'),saved[key])
            print(key,'ok',flush=True)
    for filename,levels in [('automatic',['trial']),('stencils',LEVELS)]:
        write(out/(filename+'.csv'),[row for n in CASES for l in levels
                                     for row in saved[n+'_'+l]])


def fixed_current(task):
    """Run a fresh current-only call per voltage, just as in automatic()."""
    name,branch=task
    law,solver=branch.split('/')
    rows=[]
    for j in GRID:
        q=TrialPoint(**asdict(point(name,j)))
        r=solve(q,law,solver,model_factory=TrialPair)
        if r['status']!='ok':
            raise ValueError(f'failed replay {name}/{j}')
        rows.append(dict(study=name,step=j,**r))
    return rows


def replay(out,workers,summary):
    jobs=[(s['study'],s['selected']) for s in summary if s['selected']!='none']
    native(out)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        batches=list(pool.map(fixed_current,jobs))
    write(out/'replay.csv',[r for batch in batches for r in batch])
