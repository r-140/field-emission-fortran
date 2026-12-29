"""One-factor-at-a-time physical EV-06D sweeps; feed the existing acceptance runner.

The default study certifies only selected gaps/current levels/laws. A failure
or missing result is kept as such; no synthetic values enter the checker.
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path

import numpy as np

from ev02 import GAPS
from ev03 import LEVELS,write_csv
from ev05_curve import LAWS
from ev06d import ROOT,preceding,FIELDS
from ev06d_native import build
from ev06d_transport import MovingModel

# Fixed source model: 0.16 nm launch, 0.12 nm softening. ODE tolerance and
# Gauss time quadrature fixed here; their separate variation is not implied.
BASE=(64,12,.12,2e-4) # n, number of launch groups, max scaled time step, nonlinear tolerance
STUDIES={
    'grid':(0,(32,64,96)),
    'trajectory':(2,(.24,.12,.06)),
    'launch':(1,(6,12,24)),
    'iteration':(3,(8e-4,2e-4,5e-5)),
}
SAMPLES=64
METRICS=('emitted_current_a','collected_current_a','apex_field_v_m')

def configurations():
    out={}
    for name,(index,levels) in STUDIES.items():
        for value in levels:
            c=list(BASE);c[index]=value;c=tuple(c)
            level=1/value if name in ('grid','launch') else value
            out.setdefault(c,[]).append((name,level))
    return out

def revision():
    # Fingerprint active solver files, not a fictional clean commit.
    head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    h=hashlib.sha256()
    for path in sorted((ROOT/'viz').rglob('*.py'))+sorted((ROOT/'viz/native').glob('*.c')):
        h.update(str(path.relative_to(ROOT)).encode());h.update(path.read_bytes())
    return head+'+source-'+h.hexdigest()[:16]

def run(job):
    gap,target,law,config,rev=job
    n,groups,step,tol=config
    p=preceding()[gap,64,target,law]
    captured={}
    row=dict(gap_nm=gap,target_na=target,law=law,model_id=f'{gap}nm_{target:g}nA_{law}',
             commit=rev,grid_id=f'n{n}',trajectory_step=step,launch_points=groups,
             iteration_tolerance=tol,mesh=n,segments=16,rtol=1e-7,launch_nm=.16,soft_nm=.12,
             terminal_v=float(p['terminal_v']))
    try:
        m=MovingModel(gap,n,groups,16,.16,.12,1e-7)
        a=m.solve(law,row['terminal_v'],initial_current=float(p['poisson_na']),
                  max_step=step,iteration_tolerance=tol,diagnostics=captured.update)
    except (ValueError,RuntimeError) as ex:
        a=dict(status='solver_error:'+str(ex),iterations=0)
    row.update(status=a['status'],iterations=a['iterations'],**{k:a.get(k,np.nan) for k in FIELDS})
    if a['status']=='ok':
        # Interpolate cap fields at a common normalized meridional coordinate
        # and trajectory impact/flight at common group-center coordinates.
        # These are diagnostics, not actual spatially resolved validation.
        u=(np.arange(SAMPLES)+.5)/SAMPLES
        def encode(a):
            pos=(np.arange(len(a))+.5)/len(a)
            return json.dumps(np.interp(u,pos,a).tolist(),separators=(',',':'))
        row.update(emitted_current_a=a['poisson_na']*1e-9,
                   collected_current_a=captured['collected_na']*1e-9,
                   apex_field_v_m=a['field_v_nm']*1e9,
                   cap_field_profile=encode(captured['cap_field']),
                   flight_profile=encode(captured['flight']),
                   impact_profile=encode(captured['impact']))
    else:
        row.update(**{k:'' for k in METRICS},cap_field_profile='',flight_profile='',impact_profile='')
    print(f'{row["model_id"]} {config}: {row["status"]}, I={row["poisson_na"]:.6g} nA',flush=True)
    return row

def key(row):
    return (int(row['gap_nm']),float(row['target_na']),row['law'],
            (int(row['mesh']),int(row['launch_points']),float(row['trajectory_step']),float(row['iteration_tolerance'])))

def export(rows,out,expected,rev):
    """Expand shared baseline once per study; compare only COMPLETE studies."""
    cfg=configurations()
    data=[];coverage=[];norms=[]
    for gap,target,law in expected:
        for study in STUDIES:
            items=[]
            for config,tags in cfg.items():
                for st,level in tags:
                    if st==study:
                        r=rows.get((gap,target,law,config))
                        if r and r['status']=='ok':
                            items.append(dict(r,study=study,level=level))
            ident=f'{gap}nm_{target:g}nA_{law}'
            coverage.append(dict(model_id=ident,study=study,resolved=len(items),expected=3,
                                 status='ready' if len(items)==3 else 'incomplete'))
            if len(items)!=3:continue
            items.sort(key=lambda r:r['level'],reverse=True)
            data.extend(items)
            for x,y in zip(items,items[1:]):
                def l2(k):
                    a,b=(np.array(json.loads(r[k])) for r in (x,y))
                    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))
                norms.append(dict(model_id=ident,study=study,coarse_level=x['level'],fine_level=y['level'],
                                  cap_field_rel_l2=l2('cap_field_profile'),
                                  flight_rel_l2=l2('flight_profile'),impact_rel_l2=l2('impact_profile')))
    write_csv(out/'coverage.csv',coverage)
    if norms:write_csv(out/'profile-differences.csv',norms)
    if data:write_csv(out/'convergence.csv',data)
    # The existing runner remains authoritative for scalar thresholds. Missing
    # whole models must not disappear silently from its denominator.
    report=dict(status='incomplete',solver_revision=rev,expected_models=len(expected),
                complete_studies=sum(r['status']=='ready' for r in coverage),expected_studies=len(coverage))
    if data and (ROOT/'scripts/ev06d_convergence.py').exists():
        import sys
        sys.path.insert(0,str(ROOT/'scripts'))
        from ev06d_convergence import compare,DEFAULT_TOLERANCES
        scalar=compare([{k:str(v) for k,v in r.items()} for r in data],DEFAULT_TOLERANCES,{},list(STUDIES))
        report['scalar_checker']=scalar
        if report['complete_studies']==report['expected_studies']:
            report['status']=scalar['status']
    (out/'acceptance.json').write_text(json.dumps(report,indent=2)+'\n')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gaps',type=int,nargs='+',choices=GAPS,default=[5,80])
    p.add_argument('--levels',type=int,nargs='+',choices=LEVELS,default=[10])
    p.add_argument('--laws',nargs='+',choices=LAWS,default=['energy_resolved'])
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--native',action='store_true')
    p.add_argument('--output',type=Path,default=Path('build/ev06d-independent'))
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    if a.native:os.environ['EV06D_NATIVE']=str(build(out/'ring-field.so'))
    rev=revision()+('+native' if a.native else '+scipy')
    expected=[(g,t,l) for g in sorted(set(a.gaps)) for t in sorted(set(a.levels)) for l in dict.fromkeys(a.laws)]
    cfg=configurations();rows={};saved=out/'raw.csv'
    if saved.exists():
        with saved.open() as f:
            for r in csv.DictReader(f):
                if r['commit']!=rev:raise ValueError('Solver revision/backend differs; choose a fresh output directory')
                rows[key(r)]=r
    jobs=[(g,t,l,c,rev) for g,t,l in expected for c in cfg if (g,t,l,c) not in rows]
    def record(row):
        rows[key(row)]=row
        write_csv(saved,list(rows.values()))
        export(rows,out,expected,rev)
    if a.workers==1:
        for j in jobs:record(run(j))
    elif jobs:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for f in as_completed([pool.submit(run,j) for j in jobs]):record(f.result())
    export(rows,out,expected,rev)
    print((out/'acceptance.json').read_text())
if __name__=='__main__':main()
