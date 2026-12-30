"""Generate EV-07L convergence plots from actual validated CSV records."""
import argparse
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07h import read_rows
from ev07l import expected_jobs, studies, key, valid_record, PRIMARY, LONG, config


def load(out):
    raw=read_rows(out/'raw.csv');p=read_rows(out/'impacts.csv');h=read_rows(out/'history.csv')
    return {r['run_key']:dict(row=r,points=[x for x in p if x['run_key']==r['run_key']],
                           history=[x for x in h if x['run_key']==r['run_key']]) for r in raw}


def plot(out,campaign):
    records=load(out);plan=studies(campaign)
    report=read_rows(out/'studies.csv')
    edges=read_rows(out/'transitions.csv') if (out/'transitions.csv').is_file() else []
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    styles={'meridian_unmerged':('G 4/6/8; K=A=24','o','#0072B2'),
            'azimuth_unmerged':('G=4; K=A 24/36/48','s','#D55E00'),
            'coupled_unmerged':('G 4/6/8; K=A 24/36/48','D','#009E73'),
            'merged_meridian':('K=24, A=12 (EV-07K)','^','#777777'),
            'coupled_finer':('coupled finer','D','#009E73')}
    def points(model,method,cc):
        rr=[records.get(key(model,c,method)) for c in cc]
        return [float(r['row']['spot_rms_nm']) if valid_record(r,model,c,method) else np.nan
                for r,c in zip(rr,cc)]
    for model,name,m,cc in plan:
        if model==PRIMARY and m=='moment' and name in styles:
            label,marker,color=styles[name]
            ax[0,0].plot(range(3),points(model,m,cc),marker=marker,label=label,color=color)
    ax[0,0].set(title='5 nm pair: represented footprint',xlabel='Refinement level (see studies.csv)',
                ylabel='RMS radius (nm)',xticks=[0,1,2],xticklabels=['coarse','middle','fine'])
    for name in ('long_gap_merged','long_gap_finer','merged_meridian'):
        for model,s,m,cc in plan:
            if model==LONG and s==name and m=='moment':
                ax[0,1].plot([c.groups for c in cc],points(model,m,cc),'o-',label='EV-07K moment')
                rr=[]
                from ev07h import ident
                for c in cc:
                    r=records.get(ident(model,c))
                    rr.append(float(r['row']['spot_rms_nm']) if valid_record(r,model,c,'adaptive') else np.nan)
                ax[0,1].plot([c.groups for c in cc],rr,'s--',label='EV-07I adaptive control')
    ax[0,1].set(title='80 nm single patch: merged-angle study',xlabel='G nodes per sector',ylabel='RMS radius (nm)')
    long_g=sorted({c.groups for model,_,_,cc in plan if model==LONG for c in cc})
    if long_g:ax[0,1].set_xticks(long_g)
    filtered=[s for s in report if s['law']=='energy_resolved' and s['quadrature']=='moment'
              and (int(s['gap_nm']),s['case']) in ((5,'pair'),(80,'single'))]
    labels=[s['study'].replace('_',' ') for s in filtered]
    x=np.arange(len(filtered))
    for j,m in enumerate(('current','charge','optics')):
        v=[float(s[m+'_fine_score']) if s.get(m+'_fine_score') else np.nan for s in filtered]
        ax[1,0].bar(x+(j-1)*.25,v,width=.23,label=m)
    ax[1,0].axhline(1,color='#D55E00',ls='--',label='gate threshold')
    ax[1,0].set(title='Fine transition: normalized gate scores',ylabel='Score (≤ 1 passes fine edge)',
                xticks=x,xticklabels=labels)
    ax[1,0].tick_params(axis='x',rotation=25)
    for name in styles:
        e=[e for e in edges if e['study']==name and e['gap_nm']=='5' and e['case']=='pair'
           and e['law']=='energy_resolved' and e['quadrature']=='moment']
        if e:
            label,marker,color=styles[name]
            cc=next(c for model,n,m,c in plan if model==PRIMARY and n==name and m=='moment')
            order={key(PRIMARY,c,'moment'):i for i,c in enumerate(cc[:-1])}
            xy={order[r['from_key']]:100*float(r['cov_rel']) for r in e}
            ax[1,1].plot([0,1],[xy.get(i,np.nan) for i in range(2)],marker=marker,color=color,label=label)
    ax[1,1].axhline(2,color='black',ls='--',label='2% gate')
    ax[1,1].set(title='5 nm pair: full covariance change',ylabel='Relative Frobenius difference (%)',
                xticks=[0,1],xticklabels=['coarse → middle','middle → fine'])
    for a in ax.flat:
        handles,labels=a.get_legend_handles_labels()
        if handles:a.legend(fontsize=8,loc='best')
        a.grid(alpha=.22)
    fig.suptitle('EV-07L | Same charge harmonics M=6; no change of emission law',fontsize=14)
    fig.savefig(out/'source-convergence.png',dpi=150)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--campaign',choices=('pilot','refinement','full'),default='pilot')
    a=p.parse_args();plot(a.output,a.campaign)
if __name__=='__main__':main()
