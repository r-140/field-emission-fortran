"""Combine EV-07K pilot/refinement and compare equal trajectory budgets."""
import argparse
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07k import METHODS
from ev07h import difference,read_rows,write_rows
from ev07i import valid

def analyze(rows):
    by={(int(r['gap_nm']),r['case'],r['law'],r['quadrature'],int(r['groups'])):r for r in rows}
    models=sorted({k[:3] for k in by})
    gates=[];edges=[];equal=[]
    for gap,case,law in models:
        meta=dict(gap_nm=gap,case=case,law=law);m=(gap,case,law)
        for method in ('adaptive',*METHODS):
            for levels in ((4,6,8),(6,8,12)):
                rr=[by.get((*m,method,g)) for g in levels]
                ds=[difference(a,b) if a and b and valid(a) and valid(b) else None for a,b in zip(rr,rr[1:])]
                status=dict(meta,quadrature=method,levels=';'.join(map(str,levels)),
                            resolved=sum(r is not None and valid(r) for r in rr))
                for metric in ('current','charge','optics'):
                    if all(d is not None for d in ds):
                        a,b=[d[metric+'_score'] for d in ds]
                        status[metric+'_status']='pass' if b<=1 and (a<=1 or b<a) else 'fail'
                    else:status[metric+'_status']='incomplete'
                status['status']='pass' if all(status[k+'_status']=='pass' for k in ('current','charge','optics')) else (
                    'incomplete' if status['resolved']<3 else 'fail')
                gates.append(status)
            rr=sorted([r for key,r in by.items() if key[:4]==(*m,method) and valid(r)],key=lambda r:int(r['groups']))
            for a,b in zip(rr,rr[1:]):
                edges.append(dict(meta,quadrature=method,from_groups=a['groups'],to_groups=b['groups'],**difference(a,b)))
        for g in sorted({key[-1] for key in by if key[:3]==m}):
            a=by.get((*m,'adaptive',g))
            for method in METHODS:
                b=by.get((*m,method,g))
                if a and b and valid(a) and valid(b):
                    equal.append(dict(meta,groups=g,comparison='adaptive',denominator='moment_method',quadrature=method,
                                      adaptive_spot_nm=a['spot_rms_nm'],moment_spot_nm=b['spot_rms_nm'],**difference(a,b)))
    return gates,edges,equal

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('directory',type=Path)
    p.add_argument('--refinement',type=Path);a=p.parse_args()
    dirs=[a.directory]+([a.refinement] if a.refinement else [])
    rows={r['run_key']:r for d in dirs for r in read_rows(d/'raw.csv')}
    gates,edges,equal=analyze(list(rows.values()))
    write_rows(a.directory/'acceptance.csv',gates);write_rows(a.directory/'combined-transitions.csv',edges)
    write_rows(a.directory/'equal-budget.csv',equal)
    fig,ax=plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
    styles={'adaptive':('#777777','o'),'moment':('#2269a2','s'),'moment_leverage':('#e08b36','^')}
    for m,(col,marker) in styles.items():
        rr=sorted([r for r in rows.values() if r['gap_nm']=='5' and r['case']=='pair'
                   and r['law']=='energy_resolved' and r['quadrature']==m and valid(r)],key=lambda r:int(r['groups']))
        ax[0].plot([int(r['groups']) for r in rr],[float(r['spot_rms_nm']) for r in rr],color=col,marker=marker,label=m)
        tt=[r for r in edges if r['gap_nm']==5 and r['quadrature']==m]
        ax[1].plot([int(r['to_groups']) for r in tt],[100*r['cov_rel'] for r in tt],color=col,marker=marker,label=m)
    ax[0].set_ylabel('RMS spot radius (nm)');ax[0].set_xlabel('Meridional nodes per sector')
    ax[1].set_ylabel('Covariance change (%)');ax[1].set_xlabel('Finer node count')
    ax[1].axhline(2,color='black',linestyle='--',linewidth=1,label='EV-07H tolerance')
    for axis in ax:axis.set_xticks([4,6,8,12]);axis.grid(alpha=.22);axis.legend(fontsize=8)
    fig.suptitle('EV-07K: equal-budget source quadrature, 5 nm opposing patches')
    fig.savefig(a.directory/'moment-convergence.png',dpi=160);plt.close(fig)

if __name__=='__main__':main()
