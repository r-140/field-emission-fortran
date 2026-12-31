"""Matched eight-branch voltage stencils and a targeted FN/ER equality search."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict,replace
import math

import numpy as np
from scipy.optimize import brentq

from mv08b import ROOT, BASE, LAWS, atomic_json
from mv08b_report import write
from mv08b6 import ASPECT, voltage
from mv09a import CurrentPair, native
from mv09b import Point, REFERENCE

ARCHIVE=ROOT/'experiments/mv09c'
OUT=ROOT/'build/mv09c'
STANDARD=replace(BASE,tolerance=2e-5)
FINE=replace(STANDARD,mesh=48,groups=8)
H=.0025
STEPS=(0,-2,-1,1,2)
CASES={
    'anchor':Point(4.,20.,'W_Li',8.),
    'small':Point(3.,20.,'W_Li',8.),
    'large':Point(6.,20.,'W_Li',8.),
    'lower':Point(4.,20.,'W_Li',7.),
    'higher':Point(4.,20.,'W_Li',9.),
    'molybdenum':Point(4.,20.,'Mo',8.),
    'platinum':Point(4.,20.,'Pt',8.),
    'strong':Point(6.,40.,'W_Li',9.),
    'weak':Point(6.,10.,'Pt',7.),
}


class DiagnosticPair(CurrentPair):
    def observables(self,cap,flank,group,radii,flight,f):
        result=super().observables(cap,flank,group,radii,flight,f)
        # J [A/m²] = annular current [nA] / actual panel area [nm²] × 1e9.
        # Keep the whole emitting meridian, including the untraced flank.
        result['density_a_m2']=(1e9*np.r_[cap,flank]/self.s.area[:3*self.n]).tolist()
        return result


def search(control):
    # This additional diagnostic lies outside the automatic selection box.
    # Calibrate both meshes to the same N=32 nominal field and voltage.
    m=CurrentPair(3.,10.,'Pt',control)
    cache={}
    def residual(f):
        f=float(f)
        if f not in cache:
            v=voltage(3.,10.,f)
            fn=m.vacuum('fn',v)
            er=m.vacuum(REFERENCE,v)
            closed=m.closed(REFERENCE,v,er,False)
            if closed['status']!='ok':
                raise ValueError('unresolved ER root trial')
            p=closed['current_na']
            cache[f]=dict(mesh=control.mesh,groups=control.groups,field_v_nm=f,
                          voltage_v=v,fn_l_na=fn,er_l_na=er,er_p_na=p,
                          log_ratio=math.log(fn/p),iterations=closed['iterations'],
                          charge_residual=closed['charge_residual'])
        return cache[f]['log_ratio']
    root=brentq(residual,6.6,6.8,xtol=1e-8)
    if not (residual(root-.001)>0>residual(root+.001) and abs(residual(root))<1e-7):
        raise ValueError('unverified FN/ER equality')
    return root,[dict(cache[f],is_root=f==root) for f in sorted(cache)]


def stencil(task):
    name,p,control=task
    model=DiagnosticPair(p.radius_nm,p.gap_nm,p.metal,control)
    v0=voltage(p.radius_nm,p.gap_nm,p.field_v_nm)
    rows=[]
    for step in STEPS:
        v=v0*math.exp(step*H)
        for law in LAWS:
            model.moment_error=0.
            j=dict(run_id=f'{name}_{step}_{law}',study=name,step=step,law=law,
                   method='gauss',controls=asdict(control),gap_nm=p.gap_nm,
                   nominal_first_ring_v_nm=p.field_v_nm*math.exp(step*H),
                   voltage_v=v,bias_log_offset=step*H,metal=p.metal)
            row=model.paired_full(j)
            if row['status']!='ok':
                raise ValueError(f"{j['run_id']} unresolved: {row['status']}")
            row.update(radius_nm=p.radius_nm,height_nm=ASPECT*p.radius_nm,phi_ev=model.phi,
                       max_moment_residual=model.moment_error)
            for s in ('laplace','poisson'):
                if step:
                    del row[s+'_density_a_m2']
            if step==0:
                row['panel_area_nm2']=model.s.area[:3*model.n].tolist()
                row['panel_r_nm']=model.s.r[:3*model.n].tolist()
                row['panel_z_nm']=model.s.z[:3*model.n].tolist()
            rows.append(row)
        print(name,step,'ok',flush=True)
    return rows


def sweep(out,workers):
    native(out)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        roots=[pool.submit(search,c) for c in (STANDARD,FINE)]
        jobs=[pool.submit(stencil,(label,p,STANDARD)) for label,p in CASES.items()]
        trials=[]
        for label,c,task in zip(('match','refined'),(STANDARD,FINE),roots):
            root,points=task.result()
            print(label,root,flush=True)
            trials.extend(points)
            jobs.append(pool.submit(stencil,(label,Point(3.,10.,'Pt',root),c)))
        write(out/'root_trials.csv',trials)
        results=[]
        for task in jobs:
            batch=task.result()
            atomic_json(out/(batch[0]['study']+'.json'),batch)
            results.extend(batch)
    write(out/'stencils.csv',results)


def verify_match(out):
    """Check that the near equality survives tightening far below I_L/I_P - 1."""
    from mv08b import read
    results=[]
    for r in read(out/'root_trials.csv'):
        if r['is_root']!='True':
            continue
        control=STANDARD if int(r['mesh'])==STANDARD.mesh else FINE
        model=CurrentPair(3.,10.,'Pt',control)
        v=float(r['voltage_v'])
        for law in ('fn',REFERENCE):
            empty=model.vacuum(law,v)
            # Use explicit tighter controls rather than the MV-09A defaults.
            ans=model.solve(law,v,delta=0.,resistance=0.,initial_current=empty,
                            iteration_tolerance=1e-8,max_step=control.max_step)
            if ans['status']!='ok':
                raise ValueError('failed tight check '+ans['status'])
            results.append(dict(mesh=control.mesh,groups=control.groups,law=law,
                                voltage_v=v,laplace_na=empty,tolerance=1e-8,**ans))
    write(out/'tight.csv',results)
