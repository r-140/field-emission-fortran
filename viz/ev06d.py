"""EV-06D: re-traced Poisson transport; compare against unchanged EV-05/06B."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path

import numpy as np

from ev02 import GAPS
from ev03 import LEVELS,write_csv
from ev05_curve import LAWS
from ev06d_transport import MovingModel

ROOT=Path(__file__).resolve().parents[1]
FIELDS=('poisson_na','vacuum_v','field_v_nm','field_deficit','charge_electrons',
        'charge_residual','current_residual','position_residual_nm','flight_residual',
        'flux_balance','energy_error_v','boundary_residual_v','uncovered_fraction',
        'max_path_shift_nm','flight_fs_max')


def preceding():
    with (ROOT/'experiments/ev06/nanogap.csv').open() as f:
        return {(int(r['gap_nm']),int(r['mesh']),float(r['target_na']),r['law']):r
                for r in csv.DictReader(f)}


def run_job(job):
    gap,n,groups,segments,launch,soft,label,levels,rtol=job
    old=preceding()
    # Initialize the geometry once per independently processed gap/mesh.
    model=MovingModel(gap,n,groups,segments,launch,soft,rtol)
    rows=[]
    for target in levels:
        for law in LAWS:
            a=old[gap,n,target,law]
            v=float(a['terminal_v']);frozen=float(a['poisson_na'])
            ans=model.solve(law,v,initial_current=frozen)
            row=dict(gap_nm=gap,mesh=n,resolution=label,groups=groups,
                     segments=segments,launch_nm=launch,soft_nm=soft,rtol=rtol,
                     law=law,terminal_v=v,target_na=target,laplace_circuit_na=float(a['laplace_circuit_na']),
                     fixed_path_na=frozen,fixed_path_status=a['status'],
                     status=ans['status'],iterations=ans['iterations'],
                     **{k:ans.get(k,np.nan) for k in FIELDS})
            row['ratio_moving_to_fixed']=row['poisson_na']/frozen
            row['ratio_moving_to_laplace']=row['poisson_na']/row['laplace_circuit_na']
            row['ratio_moving_to_target']=row['poisson_na']/target
            rows.append(row)
            print(f'EV-06D {gap} nm, {label}, {target:g} nA, {law}: '
                  f'{row["status"]}, I={row["poisson_na"]:.6g} nA, {ans["iterations"]} iterations',flush=True)
    return rows


def summary(rows,out):
    summaries=[]
    for law in LAWS:
        a=[r for r in rows if r['resolution']=='base' and r['law']==law]
        ok=[r for r in a if r['status']=='ok']
        def median(v):
            return float(np.median(v)) if len(v) else np.nan
        change=np.array([r['ratio_moving_to_fixed']-1 for r in ok])
        summaries.append(dict(law=law,points=len(a),resolved=len(ok),
                              median_laplace_to_target=median([r['laplace_circuit_na']/r['target_na'] for r in ok]),
                              median_fixed_to_target=median([r['fixed_path_na']/r['target_na'] for r in ok]),
                              median_moving_to_target=median([r['ratio_moving_to_target'] for r in ok]),
                              median_moving_to_fixed=median(change+1),
                              max_abs_moving_to_fixed_change=max(abs(change),default=np.nan),
                              max_path_shift_nm=max((r['max_path_shift_nm'] for r in ok),default=np.nan),
                              max_energy_error_relative=max((r['energy_error_v']/r['vacuum_v'] for r in ok),default=np.nan)))
    write_csv(out/'summary.csv',summaries)
    ref=[]
    base={(r['gap_nm'],r['target_na'],r['law']):r for r in rows if r['resolution']=='base'}
    for r in rows:
        if r['resolution']!='refined':continue
        key=(r['gap_nm'],r['target_na'],r['law'])
        if key not in base:continue
        b=base[key]
        ref.append(dict(gap_nm=key[0],target_na=key[1],law=key[2],
                        base_status=b['status'],refined_status=r['status'],
                        base_current_na=b['poisson_na'],refined_current_na=r['poisson_na'],
                        relative_current_change=(b['poisson_na']/r['poisson_na']-1)
                        if b['status']==r['status']=='ok' else np.nan))
    if ref:write_csv(out/'refinement.csv',ref)


def plot(rows,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
    targets=sorted({r['target_na'] for r in rows if r['resolution']=='base'})
    target=10 if 10 in targets else targets[0]
    for law in LAWS:
        a=[r for r in rows if r['resolution']=='base' and r['law']==law and r['target_na']==target and r['status']=='ok']
        if not a:continue
        x=[r['gap_nm'] for r in a]
        ax[0].plot(x,[100*(r['ratio_moving_to_fixed']-1) for r in a],'o-',label=law.replace('_',' '))
        ax[1].plot(x,[r['ratio_moving_to_target'] for r in a],'o-',label=law.replace('_',' '))
    ax[0].axhline(0,color='gray',ls=':')
    ax[1].axhline(1,color='gray',ls=':')
    ax[0].set(title=f'Re-traced versus frozen paths · {target:g} nA',ylabel='Current change (%)')
    ax[1].set(title=f'Re-traced Poisson / measured current · {target:g} nA',ylabel='Current ratio',yscale='log')
    for a in ax:
        a.set(xscale='log',xlabel='Gap (nm)');a.set_xticks(GAPS,labels=[str(g) for g in GAPS])
        a.grid(alpha=.2);a.legend(frameon=False)
    fig.savefig(out/'comparison.png',dpi=150);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gaps',type=int,nargs='+',choices=GAPS,default=list(GAPS))
    parser.add_argument('--levels',type=int,nargs='+',choices=LEVELS,default=list(LEVELS))
    parser.add_argument('--refine',action='store_true',help='Add EV-06B matched fine controls at 5 and 80 nm, 10/50 nA')
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--output',type=Path,default=Path('build/ev06d'))
    args=parser.parse_args()
    if args.workers<1:
        parser.error('--workers must be positive')
    out=args.output;out.mkdir(parents=True,exist_ok=True)
    jobs=[(g,64,12,16,.16,.12,'base',tuple(sorted(set(args.levels))),1e-7) for g in sorted(set(args.gaps))]
    if args.refine:
        levels=tuple(x for x in (10,50) if x in args.levels)
        jobs.extend((g,128,24,32,.08,.06,'refined',levels,5e-8)
                    for g in (5,80) if g in args.gaps and levels)
    rows=[]
    def record(a):
        rows.extend(a)
        rows.sort(key=lambda r:(r['resolution'],r['gap_nm'],r['target_na'],LAWS.index(r['law'])))
        # Save complete gap batches, preserving failed statuses.
        write_csv(out/'nanogap.csv',rows)
        summary(rows,out)
    if args.workers==1:
        for job in jobs:record(run_job(job))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for future in as_completed([pool.submit(run_job,job) for job in jobs]):
                record(future.result())
    plot(rows,out)


if __name__=='__main__':
    main()
