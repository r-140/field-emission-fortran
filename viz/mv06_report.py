"""Summarize paired MV-06 calculations and explicitly labeled archive controls."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from ev03 import write_csv
from ev07l import archived, config, key, PRIMARY, LONG

ROOT=Path(__file__).resolve().parents[1]


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def archive_axis(out):
    folder=ROOT/'experiments/ev06d'
    acceptance=json.loads((folder/'independent/acceptance.json').read_text())
    coverage=read(folder/'independent/coverage.csv')
    studies={'grid','trajectory','launch','iteration'}
    models={r['model_id'] for r in coverage}
    qualified={m for m in models if {r['study'] for r in coverage
                                      if r['model_id']==m and r['status']=='ready'}==studies}
    if acceptance['status']!='pass' or len(coverage)!=24:
        raise ValueError('EV-06D convergence archive is incomplete')
    if len(qualified)!=6:
        raise ValueError('EV-06D archive qualification is incomplete')
    rows=[]
    for r in read(folder/'validation/nanogap.csv'):
        if r['resolution']!='base':
            continue
        model=f"{r['gap_nm']}nm_{r['target_na']}nA_{r['law']}"
        row=dict(gap_nm=int(r['gap_nm']),law=r['law'],target_label_na=float(r['target_na']),
                 terminal_v=float(r['terminal_v']),status=r['status'],
                 qualification='independent_EV06D_controls' if model in qualified else 'stationary_only',
                 voltage_condition='fixed_terminal_with_circuit')
        if r['status']=='ok':
            row.update(laplace_na=float(r['laplace_circuit_na']),
                       poisson_na=float(r['poisson_na']),
                       current_error=float(r['laplace_circuit_na'])/float(r['poisson_na'])-1,
                       field_deficit_at_poisson_vacuum_v=float(r['field_deficit']),
                       poisson_vacuum_v=float(r['vacuum_v']),
                       charge_electrons=float(r['charge_electrons']))
        rows.append(row)
    keys=list(dict.fromkeys(k for row in rows for k in row))
    write_csv(out/'archived-axis.csv',[{k:r.get(k,'') for k in keys} for r in rows])


def archive_3d(out):
    folder=ROOT/'experiments/ev07l'
    summary=json.loads((folder/'summary.json').read_text())
    if summary['status_counts'] != {'pass':5,'fail':0,'invalid':0,'incomplete':0}:
        raise ValueError('EV-07L pilot convergence not qualified')
    pick=[(PRIMARY,config(8,24),'moment'),(LONG,config(8,24,12),'moment')]
    expected={key(*p):p for p in pick}
    # Revalidate raw points, charge balance, histories and all model controls.
    records=archived(expected,[folder])
    if set(records)!=set(expected):
        raise ValueError('Missing EV-07L archive')
    rows=[]
    for k,item in records.items():
        r=item['row']
        l,p=float(r['vacuum_na']),float(r['poisson_na'])
        rl,rp=float(r['vacuum_spot_rms_nm']),float(r['spot_rms_nm'])
        al,ap=float(r['vacuum_axis_ratio']),float(r['footprint_axis_ratio'])
        rows.append(dict(run_key=k,gap_nm=int(r['gap_nm']),case=r['case'],law=r['law'],
                         terminal_v=float(r['terminal_v']),laplace_na=l,poisson_na=p,
                         current_error=l/p-1,laplace_spot_rms_nm=rl,poisson_spot_rms_nm=rp,
                         spot_error=rl/rp-1,laplace_axis_ratio=al,poisson_axis_ratio=ap,
                         axis_ratio_error=al/ap-1,
                         centroid_shift_nm=float(np.hypot(
                            float(r['vacuum_centroid_x_nm'])-float(r['centroid_x_nm']),
                            float(r['vacuum_centroid_y_nm'])-float(r['centroid_y_nm']))),
                         charge_electrons=float(r['charge_electrons']),
                         qualification='EV07L_unmerged_meridian' if r['case']=='pair' else 'EV07L_fixed_A12_meridian',
                         voltage_condition='fixed_terminal_with_circuit'))
    write_csv(out/'archived-3d.csv',rows)


def compare_tips(rows):
    by={(r['gap_nm'],r['nominal_first_ring_v_nm'],r['law'],r['mesh']):r for r in rows}
    if len(by)!=len(rows):
        raise ValueError('Duplicate tip comparison key')
    pairs=[]
    for k,r in by.items():
        if k[-1]!='64':
            continue
        b=by[k[:-1]+('32',)]
        if not np.isclose(float(b['voltage_v']),float(r['voltage_v']),rtol=1e-9,atol=0.):
            raise ValueError('Refinement changed vacuum voltage')
        meta=dict(gap_nm=k[0],nominal_first_ring_v_nm=k[1],law=k[2],voltage_v=r['voltage_v'])
        if r['status']!='ok' or b['status']!='ok':
            pairs.append(dict(meta,status='unresolved'))
            continue
        comp={name+'_change':float(r[name])/float(b[name])-1 for name in
              ('laplace_na','poisson_na','laplace_first_ring_v_nm','field_v_nm',
               'laplace_effective_area_nm2','poisson_effective_area_nm2',
               'laplace_spot_rms_nm','poisson_spot_rms_nm')}
        # The largest numerical change in the paired error is a sensitivity
        # indicator, not an upper bound on the discretization error.
        comp.update({name+'_coarse':float(b[name]) for name in ('current_error','field_error','spot_error','area_error')})
        comp.update({name+'_fine':float(r[name]) for name in ('current_error','field_error','spot_error','area_error')})
        pairs.append(dict(meta,status='sensitivity_only',**comp))
    return pairs


def plot(out, tips):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cross=read(out/'planar-crossings.csv')
    fig,ax=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    styles={'fn':'--','planar_mg':'-'}
    for metric,a in zip(('current','field'),ax):
        for law,ls in styles.items():
            for tol,color in zip((.01,.05,.1),('tab:blue','tab:orange','tab:green')):
                r=[x for x in cross if x['material']=='W_Li' and x['law']==law and
                   x['metric']==metric and float(x['tolerance'])==tol]
                r.sort(key=lambda x:float(x['gap_nm']))
                if r:
                    a.plot([float(x['gap_nm']) for x in r],[float(x['field_v_nm']) for x in r],
                           ls=ls,marker='o',ms=4,color=color,label=f'{law} · {tol:.0%}')
        gaps=np.geomspace(5,10000,300)
        a.plot(gaps,np.minimum(8,5000/gaps),color='gray',ls=':',label='scan ceiling')
        a.set(xscale='log',xlabel='Gap (nm)',ylabel='Nominal field at crossing (V/nm)',
              title=f'{metric.capitalize()} error threshold',ylim=(0,8.3))
        a.grid(alpha=.22);a.legend(fontsize=8,loc='lower left')
    fig.suptitle('MV-06A · W_Li, 4.50 eV · classical planar transport')
    fig.savefig(out/'planar-boundaries.png',dpi=150)
    plt.close(fig)
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for column,gap in enumerate((5,80)):
        for row,metric in enumerate(('current_error','field_error')):
            a=ax[row,column]
            for law,ls in styles.items():
                for mesh,marker in [('32','o'),('64','s')]:
                    r=[x for x in tips if x['gap_nm']==str(gap) and x['law']==law and x['mesh']==mesh and x['status']=='ok']
                    r.sort(key=lambda x:float(x['nominal_first_ring_v_nm']))
                    if r:
                        a.plot([float(x['nominal_first_ring_v_nm']) for x in r],
                               [100*abs(float(x[metric])) for x in r],
                               ls=ls,marker=marker,label=f'{law}, N={mesh}')
            for tol in (1,5,10):
                a.axhline(tol,color='gray',lw=.8,ls=':')
            a.set(yscale='log',xlabel='Base-grid nominal first-ring field (V/nm)',
                  ylabel=f'{metric.split("_")[0].capitalize()} error (%)',title=f'{gap} nm gap')
            a.grid(alpha=.2)
            if row==0: a.legend(fontsize=8)
    fig.suptitle('MV-06B · rounded tip, matched vacuum voltage')
    fig.savefig(out/'tip-validity.png',dpi=150)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    a=parser.parse_args()
    tip=read(a.output/'tip-pairs.csv')
    expected={(str(g),str(f),l,str(n)) for g in (5,80) for l in ('fn','planar_mg')
              for n,fields in [(32,(4,6,8,9)),(64,(8,9))] for f in fields}
    observed={(r['gap_nm'],r['nominal_first_ring_v_nm'],r['law'],r['mesh']) for r in tip}
    if observed!=expected:
        raise ValueError('Incomplete tip sweep')
    validity=[]
    for r in tip:
        for metric in ('current_error','field_error','spot_error','area_error'):
            for tol in (.01,.05,.10):
                ok=r['status']=='ok'
                value=float(r[metric]) if ok else np.nan
                validity.append(dict(gap_nm=r['gap_nm'],law=r['law'],mesh=r['mesh'],
                  nominal_first_ring_v_nm=r['nominal_first_ring_v_nm'],voltage_v=r['voltage_v'],
                  metric=metric,tolerance=tol,signed_error=value,
                  status=('pass' if abs(value)<=tol else 'fail') if ok else 'unresolved'))
    write_csv(a.output/'tip-validity.csv',validity)
    rows=compare_tips(tip)
    keys=list(dict.fromkeys(k for row in rows for k in row))
    write_csv(a.output/'tip-refinement.csv',[{k:r.get(k,'') for k in keys} for r in rows])
    archive_axis(a.output);archive_3d(a.output)
    plot(a.output,tip)


if __name__=='__main__':
    main()
