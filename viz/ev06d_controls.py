"""One-factor-at-a-time trajectory controls, independent of combined refinement."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import os

import numpy as np
from ev03 import write_csv
from ev06d import ROOT,preceding,FIELDS
from ev06d_transport import MovingModel
from ev06d_validation import numeric_rows
from ev06d_native import build

# Base has 64 cap panels, 12 groups, 16 Gauss-time nodes, .16 nm launch,
# .12 nm Plummer softening, and rtol 1e-7. Change one numerical variable
# per control while all geometry, launch and material inputs remain fixed.
CASES={
    'time32':(64,12,32,.16,.12,1e-7),
    'groups24':(64,24,16,.16,.12,1e-7),
    'mesh128':(128,12,16,.16,.12,1e-7),
    'ode_tight':(64,12,16,.16,.12,1e-8),
    # These are SOURCE sensitivity controls rather than pure discretization.
    'launch_half':(64,12,16,.08,.12,1e-7),
    'soft_half':(64,12,16,.16,.06,1e-7),
}


def run(job):
    gap,case=job;n,g,s,launch,soft,rtol=CASES[case]
    law='energy_resolved';target=10.
    base=next(r for r in numeric_rows(ROOT/'experiments/ev06d/nanogap.csv')
              if r['gap_nm']==gap and r['law']==law and r['target_na']==target)
    p=preceding()[gap,64,target,law]
    m=MovingModel(gap,n,g,s,launch,soft,rtol)
    ans=m.solve(law,float(p['terminal_v']),initial_current=float(p['poisson_na']))
    current=ans.get('poisson_na',np.nan)
    row=dict(gap_nm=gap,target_na=target,law=law,case=case,mesh=n,groups=g,segments=s,
             launch_nm=launch,soft_nm=soft,rtol=rtol,
             status=ans['status'],iterations=ans['iterations'],
             baseline_na=base['poisson_na'],**{k:ans.get(k,np.nan) for k in FIELDS},
             relative_current_change=current/base['poisson_na']-1)
    print(f'EV-06D independent {gap} nm, {case}: {ans["status"]}, change={row["relative_current_change"]:.5g}',flush=True)
    return row


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gaps',type=int,nargs='+',choices=(5,80),default=[5,80])
    p.add_argument('--cases',nargs='+',choices=CASES,default=list(CASES))
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--native',action='store_true')
    p.add_argument('--output',type=Path,default=Path('build/ev06d-controls'))
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    if a.native:os.environ['EV06D_NATIVE']=str(build(out/'ring-field.so'))
    jobs=[(g,c) for g in a.gaps for c in a.cases];rows=[]
    def record(row):
        rows.append(row)
        rows.sort(key=lambda r:(r['gap_nm'],list(CASES).index(r['case'])))
        write_csv(out/'controls.csv',rows)
    if a.workers==1:
        for j in jobs:record(run(j))
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for future in as_completed([pool.submit(run,j) for j in jobs]):record(future.result())


if __name__=='__main__':
    main()
