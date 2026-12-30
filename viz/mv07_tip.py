"""MV-07C/D: fixed-vacuum-voltage rounded-tip cancellation screen.

Reuse MV-06B and extend its nominal first-ring field window. Every charged
branch keeps its own self-consistent emission and trajectories; failed
solutions remain explicitly unresolved, never interpreted as zero current.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import csv
import os

import numpy as np

from ev03 import write_csv
from ev02_field import field as unit_field
from ev06d_native import build
from mv06_tip import PairedModel

ROOT=Path(__file__).resolve().parents[1]
FIELDS=(10.5,12.0,13.0)  # nominal first-ring field [V/nm], below common SN ceiling


class SeededPair(PairedModel):
    """Retry only the numerical starting current, with no change to the physics."""

    def solve(self,law,applied,**kwargs):
        lap=kwargs.pop('initial_current',None)
        self.attempts=[]
        # High-field Laplace MG can vastly overshoot the charged current:
        # initialize from fractions of the same-law empty-gap current.
        # The inherited fixed-point solver still recomputes I, charge,
        # field and trajectories; the seed is never a constraint.
        fractions=(.4,.15,.75) if law=='planar_mg' else (1.,.4,.1)
        for frac in fractions:
            result=super().solve(law,applied,initial_current=lap*frac if lap else None,**kwargs)
            self.attempts.append(f'{frac:g}:{result["status"]}')
            if result['status']!='ok':
                print(f'{self.gap:g} nm, {law}, seed {frac:g}: {result["status"]}',flush=True)
            if result['status']=='ok':
                break
        return result


def job(args):
    gap,nominal,n=args
    groups,segments,launch,soft,rtol,step,tol=(6,12,.16,.12,1e-7,.12,2e-4) if n==32 else (12,16,.08,.06,5e-8,.08,1e-4)
    model=SeededPair(gap,n,groups,segments,launch,soft,rtol)
    base=model.s.field[0] if n==32 else unit_field(gap,32)[0][0]
    v=nominal/base
    rows=[]
    for law in ('fn','planar_mg'):
        model.attempts=[]
        row=model.paired(law,nominal,step,tol,voltage=v)
        row['seed_attempts']=';'.join(model.attempts)
        row['source']='mv07_new'
        rows.append(row)
        print(gap,nominal,n,law,row['status'],row.get('poisson_na'),row['seed_attempts'],flush=True)
    return rows


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    write_csv(path,[{k:r.get(k,'') for k in keys} for r in rows])


def pair_rows(rows):
    by={}
    for r in rows:
        key=tuple(float(r[k]) for k in ('gap_nm','mesh','nominal_first_ring_v_nm'))
        p=by.setdefault(key,{})
        if r['law'] in p: raise ValueError(f'duplicate law {key}')
        p[r['law']]=r
    result=[]
    for k,p in sorted(by.items()):
        if set(p)!= {'fn','planar_mg'}:raise ValueError(f'unmatched pair {k}')
        f,m=p['fn'],p['planar_mg']
        if f['source']!=m['source']: raise ValueError(f'unmatched source {k}')
        controls=('gap_nm','mesh','groups','segments','launch_nm','soft_nm','rtol','max_step','tolerance','voltage_v','phi_ev')
        if any(not np.isclose(float(f[c]),float(m[c]),rtol=1e-10,atol=0) for c in controls):
            raise ValueError(f'not a matched-voltage/control pair {k}')
        meta=dict(gap_nm=k[0],mesh=k[1],nominal_first_ring_v_nm=k[2],voltage_v=float(f['voltage_v']),
                  source=f['source'],fn_status=f['status'],mg_status=m['status'])
        if f['status']!='ok' or m['status']!='ok':
            result.append(dict(meta,status='unresolved'))
            continue
        lf,lm,pf,pm=map(float,(f['laplace_na'],m['laplace_na'],f['poisson_na'],m['poisson_na']))
        if min(lf,lm,pf,pm)<=0 or not np.all(np.isfinite([lf,lm,pf,pm])):
            raise ValueError('nonpositive or invalid matched current')
        a,b,c,d=np.log([lf,lm,pf,pm])
        g=a-d
        flags={}
        for tol in (.01,.05,.10,.20):
            flags[f'fn_pass_mg_fail_{int(tol*100)}pct']=bool(abs(lf/pf-1)<=tol and abs(lm/pm-1)>tol)
            flags[f'cancellation_candidate_{int(tol*100)}pct']=bool(abs(np.expm1(g))<=tol and
                (a-b)*(b-d)<0 and abs(np.expm1(a-b))>tol and abs(np.expm1(b-d))>tol)
        result.append(dict(meta,status='resolved',lf_na=lf,lm_na=lm,pf_na=pf,pm_na=pm,
                           g=g,relative_error=abs(np.expm1(g)),log_barrier_laplace=a-b,
                           log_vacuum_mg=b-d,log_vacuum_fn=a-c,log_barrier_poisson=c-d,
                           interaction=(d-c)-(b-a),
                           fn_same_law_error=lf/pf-1,mg_same_law_error=lm/pm-1,
                           lf_pm_first_ring_field_error=float(f['laplace_first_ring_v_nm'])/float(m['field_v_nm'])-1,
                           lf_pm_area_error=float(f['laplace_effective_area_nm2'])/float(m['poisson_effective_area_nm2'])-1,
                           lf_pm_spot_error=float(f['laplace_spot_rms_nm'])/float(m['poisson_spot_rms_nm'])-1,
                           pm_charge_electrons=float(m['charge_electrons']),**flags))
    return result


def refinement(rows):
    a=next(r for r in rows if r['gap_nm']==80 and r['mesh']==32 and r['nominal_first_ring_v_nm']==13)
    b=next((r for r in rows if r['gap_nm']==80 and r['mesh']==64 and r['nominal_first_ring_v_nm']==13),None)
    if b is None:
        return dict(gap_nm=80,nominal_first_ring_v_nm=13,voltage_v=a['voltage_v'],
                    base_status=a['status'],refined_status='not_requested',status='not_requested')
    if not np.isclose(a['voltage_v'],b['voltage_v'],rtol=1e-10,atol=0.):
        raise ValueError('refinement changed vacuum voltage')
    result=dict(gap_nm=80,nominal_first_ring_v_nm=13,voltage_v=a['voltage_v'],
                base_status=a['status'],refined_status=b['status'])
    if a['status']!='resolved' or b['status']!='resolved':
        return dict(result,status='unresolved')
    for k in ('lf_na','lm_na','pf_na','pm_na'):
        result[k+'_relative_change']=b[k]/a[k]-1
    return dict(result,status='combined_sensitivity_only',g_base=a['g'],g_refined=b['g'],
                g_change=b['g']-a['g'],current_error_base=a['relative_error'],
                current_error_refined=b['relative_error'],
                current_error_change=b['relative_error']-a['relative_error'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/mv07cd'))
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--native',action='store_true')
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--refine-only',action='store_true',help='Only N=64 high-field check; write separate checkpoint')
    group.add_argument('--base-only',action='store_true',help='Run the six N=32 pairs without the expensive N=64 check')
    parser.add_argument('--report-only',action='store_true',help='Use recorded new rows instead of rerunning')
    a=parser.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    path=a.output/('new-tip-refined.csv' if a.refine_only else 'new-tip-runs.csv')
    if a.report_only:
        new=read(path)
        if not a.refine_only and not a.base_only and not any(float(r['mesh'])==64 for r in new):
            new+=read(a.output/'new-tip-refined.csv')
            write(path,new)
    else:
        if a.native:
            os.environ['EV06D_NATIVE']=str(build(a.output/'ring-field.so').resolve())
        jobs=[(80,13.,64)] if a.refine_only else [(g,f,32) for g in (5,80) for f in FIELDS]
        if not a.refine_only and not a.base_only: jobs.append((80,13.,64))
        new=[]
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for future in as_completed([pool.submit(job,j) for j in jobs]):
                new.extend(future.result())
                new.sort(key=lambda r:(r['gap_nm'],r['mesh'],r['nominal_first_ring_v_nm'],r['law']))
                write(path,new)  # checkpoint after every completed pair
    if a.refine_only: return
    keys={(float(r['gap_nm']),float(r['mesh']),float(r['nominal_first_ring_v_nm']),r['law']) for r in new}
    expected={(g,32,f,l) for g in (5,80) for f in FIELDS for l in ('fn','planar_mg')}
    if not a.base_only: expected |= {(80,64,13.,l) for l in ('fn','planar_mg')}
    if keys!=expected or len(new)!=len(expected): raise ValueError('incomplete or duplicate new tip sweep')
    old=read(ROOT/'experiments/mv06/tip-pairs.csv')
    for r in old: r['source']='mv06_archive'
    pairs=pair_rows(old+new)
    write(a.output/'tip-cancellation.csv',pairs)
    write(a.output/'tip-refinement.csv',[refinement(pairs)])


if __name__=='__main__':main()
