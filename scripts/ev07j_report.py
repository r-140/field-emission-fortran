"""Plot the measured convergence and tail leverage from EV-07J records."""
import argparse
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07j import studies,config
from ev07h import ident,read_rows

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('--campaign',choices=('pilot','full','coupled'),default='pilot')
    args=parser.parse_args();out=args.directory
    rows={r['run_key']:r for r in read_rows(out/'raw.csv') if r['status']=='ok'}
    if not rows:raise ValueError('no valid runs to plot')
    plan=studies('full' if args.campaign=='coupled' else args.campaign)
    # Plot primary studies only, even when the full multi-model matrix is
    # supplied; all other model results remain in the CSV tables.
    plan=[s for s in plan if s[0] in ((5,'pair','energy_resolved'),(80,'single','energy_resolved'))]
    if args.campaign=='full':
        plan=[s for s in plan if s[0][0]==5 or s[1]=='group_refinement']
    elif args.campaign=='coupled':
        plan=[s for s in plan if s[0]==(5,'pair','energy_resolved') and s[1]=='coupled_source']
    n=len(plan)
    fig,ax=plt.subplots(n,3,figsize=(11,2.7*n),squeeze=False,layout='constrained')
    for i,(model,name,kind,cc) in enumerate(plan):
        rr=[rows.get(ident(model,c)) for c in cc]
        labels=[f'{c.groups}/{c.azimuth}/{c.angular_groups}/{c.modes}' for c in cc]
        for j,(col,title,scale) in enumerate([
            ('poisson_na','Current (µA)',1e-3),('charge_electrons','Expected electrons',1.),
            ('spot_rms_nm','RMS spot radius (nm)',1.)]):
            y=[float(r[col])*scale if r else np.nan for r in rr]
            a=ax[i,j];a.plot(range(3),y,'o-',color='#276c9b')
            a.set_xticks(range(3),labels,fontsize=8);a.grid(alpha=.22);a.set_title(title,fontsize=10)
            a.ticklabel_format(axis='y',style='plain',useOffset=False)
            if j==0:a.set_ylabel(name.replace('_',' ')+'\n'+str(model[0])+' nm')
    fig.suptitle('EV-07J: stationary source refinement (groups / K / A / M)',fontsize=14)
    fig.savefig(out/'source-convergence.png',dpi=150)
    plt.close(fig)
    tails=read_rows(out/'tail.csv')
    keys=[ident((5,'pair','energy_resolved'),config(g=8)),
          *[ident((80,'single','energy_resolved'),config(g=g)) for g in (6,8,12)]]
    tr={r['run_key']:r for r in tails if r['tail']=='outermost_group'}
    labels=['5 nm · 8 groups','80 nm · 6 groups','80 nm · 8 groups','80 nm · 12 groups']
    if args.campaign=='coupled':
        model,_,_,cc=plan[0]
        keys=[ident(model,c) for c in cc]
        labels=[f'G={c.groups}, K=A={c.azimuth}, M={c.modes}' for c in cc]
    available=[(k,label) for k,label in zip(keys,labels) if k in tr]
    fig,a=plt.subplots(figsize=(8,4.4),layout='constrained')
    x=np.arange(len(available));width=.36
    a.bar(x-width/2,[100*float(tr[k]['flux_fraction']) for k,_ in available],width,label='Current share',color='#276c9b')
    a.bar(x+width/2,[100*float(tr[k]['trace_fraction']) for k,_ in available],width,label='Share of trace(covariance)',color='#e08b36')
    a.set_xticks(x,[label for _,label in available],rotation=12)
    a.set_ylabel('Share (%)');a.set_title('Outermost represented meridional group')
    a.legend();a.grid(axis='y',alpha=.2);a.set_axisbelow(True)
    fig.savefig(out/'tail-leverage.png',dpi=160);plt.close(fig)

if __name__=='__main__':main()
