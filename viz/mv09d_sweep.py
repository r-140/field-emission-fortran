"""Fresh MV-09C decisions followed by an independent matched-branch sweep."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict,replace
import math

from mv08b import atomic_json
from mv08b_report import write
from mv08b6 import ASPECT, voltage
from mv09a import native, MARGIN, gate
from mv09b import select_law, CURVED, RESERVE
from mv09c import solve, TOLS, remaining
from mv09c_sweep import H, STEPS, STANDARD, FINE
from mv09d_design import (BRACKETS, HOLDOUT, LAWS_TESTED, TrialPair, TrialPoint,
                           boundary, design)

LEVELS={'standard':STANDARD,'fine':FINE}


def requests(name):
    for tol in TOLS:
        yield 'guarded',tol,0
        yield 'trial',tol,0
    if name not in HOLDOUT:
        for step in STEPS:
            if step:
                yield 'trial',BRACKETS[name.split('_')[0]][-1],step


def decide(task):
    name,p=task
    rows=[]
    for mode,tol,step in requests(name):
        q=replace(p,field_v_nm=p.field_v_nm*math.exp(step*H))
        if mode=='trial':
            row=solve(TrialPoint(**asdict(q)),tolerance=tol,model_factory=TrialPair)
        else:
            row=solve(q,tolerance=tol)
        rows.append(dict(study=name,mode=mode,step=step,**row))
    print(name,'decisions',[r['status'] for r in rows],flush=True)
    return rows


def stencil(task):
    name,p,level=task
    control=LEVELS[level]
    model=TrialPair(p.radius_nm,p.gap_nm,p.metal,control)
    # Both meshes see identical applied voltages, calibrated on N=32.
    v0=voltage(p.radius_nm,p.gap_nm,p.field_v_nm)
    rows=[]
    for step in STEPS:
        for law in LAWS_TESTED:
            model.moment_error=0.
            job=dict(run_id=f'{name}_{level}_{step}_{law}',study=name,step=step,law=law,
                     method='gauss',controls=asdict(control),gap_nm=p.gap_nm,
                     nominal_first_ring_v_nm=p.field_v_nm*math.exp(step*H),
                     voltage_v=v0*math.exp(step*H),bias_log_offset=step*H,metal=p.metal)
            row=model.paired_full(job)
            if row['status']!='ok':
                raise ValueError(f"{job['run_id']} unresolved: {row['status']}")
            row.update(radius_nm=p.radius_nm,height_nm=ASPECT*p.radius_nm,phi_ev=model.phi,
                       max_moment_residual=model.moment_error,level=level)
            rows.append({k:v for k,v in row.items() if not isinstance(v,list)})
    print(name,level,'ok',flush=True)
    return rows


def fine_probes(points):
    """Repeat the two boundary tests at fixed V with N=48/G=8, without closure."""
    for name,p in points.items():
        if name in HOLDOUT:
            continue
        model=TrialPair(p.radius_nm,p.gap_nm,p.metal,FINE)
        v=voltage(p.radius_nm,p.gap_nm,p.field_v_nm)
        f=float(model.s.field[0])*v
        q=TrialPoint(p.radius_nm,p.gap_nm,p.metal,f)
        tol=BRACKETS[name.split('_')[0]][-1]
        law,why,estimate=select_law(model,q,'auto',tol)
        budget=remaining(tol,estimate+RESERVE if law==CURVED else 0.)
        probe=model.first_update(law,v) if budget>MARGIN else {}
        reason=gate(probe,budget)[0] if probe else 'tight_tolerance'
        yield dict(study=name,mesh=FINE.mesh,groups=FINE.groups,voltage_v=v,field_v_nm=f,
                   tolerance=tol,law=law,law_estimate=estimate,law_reason=why,
                   solver='laplace' if reason=='within_limit' else 'poisson',
                   solver_budget=budget,solver_reason=reason,**probe)


def sweep(out,workers):
    native(out)
    trials=[r for name in BRACKETS for r in boundary(name)]
    write(out/'brackets.csv',trials)
    points=design(trials)
    write(out/'fine_probes.csv',list(fine_probes(points)))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        batches=list(pool.map(decide,points.items()))
        write(out/'decisions.csv',[r for batch in batches for r in batch])
        jobs=[(n,p,l) for l in ('fine','standard') for n,p in points.items()
              if l=='standard' or n not in HOLDOUT]
        results=[]
        for (n,p,l),batch in zip(jobs,pool.map(stencil,jobs)):
            atomic_json(out/f'{n}_{l}.json',batch)
            results.extend(batch)
    write(out/'stencils.csv',results)
