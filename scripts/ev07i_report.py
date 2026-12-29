"""Generate comparable resolution plots and an explicit convergence gate."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07i import key, plan, valid, MIDPOINT, METHODS
from ev07h import read_rows, write_rows, difference

TAGS=('current','charge','optics')
def gate(rows,model,method,study,levels,keys):
    selected=[rows.get(k) for k in keys]
    good=[r is not None and valid(r) for r in selected]
    item=dict(gap_nm=model[0],case=model[1],law=model[2],quadrature=method,study=study,
              levels=';'.join(map(str,levels)),resolved=sum(good),expected=len(levels),
              status='incomplete')
    for tag in TAGS:item[tag+'_status']='incomplete'
    if all(good):
        ds=[difference(a,b) for a,b in zip(selected,selected[1:])]
        for metric in TAGS:
            scores=[d[metric+'_score'] for d in ds]
            # Three-level EV-07H criterion. Two-level intervals are
            # sensitivities only and cannot certify convergence.
            ok=scores[-1]<=1 and (len(scores)==1 or scores[-2]<=1 or scores[-1]<scores[-2])
            item[metric+'_status']='pass' if ok else 'fail'
            item[metric+'_fine_score']=scores[-1]
        item['status']='pass' if all(item[m+'_status']=='pass' for m in TAGS) else 'fail'
        if len(levels)==2:item['status']='pairwise_'+item['status']
    return item

def acceptance(rows,campaign):
    gs=[]
    cases=sorted({k[:3] for k in plan(campaign)})
    for model in cases:
        for method in (MIDPOINT,*METHODS):
            if campaign=='pilot':
                if model[0]==5:
                    levels=(2,4,6);fine=(4,6,8)
                else:
                    levels=(2,4,6) if method==MIDPOINT else (4,6);fine=None
                gs.append(gate(rows,model,method,'groups',levels,[(*model,method,g,32,12) for g in levels]))
                if fine and method!=MIDPOINT:
                    gs.append(gate(rows,model,method,'groups_fine',fine,[(*model,method,g,32,12) for g in fine]))
            elif method!=MIDPOINT:
                for study,levels,keys in [
                    ('groups',(2,4,6),[(*model,method,g,32,12) for g in (2,4,6)]),
                    ('groups_fine',(6,8,12),[(*model,method,g,32,12) for g in (6,8,12)]),
                    ('mesh',(24,32,48),[(*model,method,6,m,12) for m in (24,32,48)]),
                    ('angular_groups',(8,12,24),[(*model,method,6,32,a) for a in (8,12,24)])]:
                    gs.append(gate(rows,model,method,study,levels,keys))
    return gs

def plot(rows,out):
    groups=sorted({(k[0],k[1],k[2]) for k in rows})
    # Limit the overview plot to the two target WKB cases. Full data and
    # pass/fail gates for every case remain in CSV, avoiding an unreadable plot.
    target=[g for g in [(5,'pair','energy_resolved'),(80,'single','energy_resolved')] if g in groups]
    if not target:return
    fig,ax=plt.subplots(len(target),4,figsize=(14,3.8*len(target)),squeeze=False,layout='constrained')
    styles={MIDPOINT:('#616b76','o'), 'weighted':('#1976b8','s'),'adaptive':('#dc7426','D')}
    for axes,model in zip(ax,target):
        cols=[('poisson_na','Current (µA)',1e-3),('charge_electrons','Expected cap electrons',1.),
              ('spot_rms_nm','RMS spot radius (nm)',1.),
              ('centroid_x_nm','Centroid x (nm)',1.) if model[0]==80 else ('footprint_axis_ratio','Principal-axis ratio',1.)]
        for j,(k,title,scale) in enumerate(cols):
            a=axes[j]
            for method,(color,marker) in styles.items():
                sample=sorted([r for kk,r in rows.items() if kk[:4]==(*model,method)
                               and kk[5:]==(32,12) and valid(r)],key=lambda r:int(r['groups']))
                if sample:a.plot([int(r['groups']) for r in sample],[float(r[k])*scale for r in sample],
                                 color=color,marker=marker,label=method)
            a.set_title(f'{model[0]} nm · {model[1]}\n{title}')
            a.set_xlabel('Meridional trajectory groups')
            a.grid(alpha=.22)
            a.ticklabel_format(useOffset=False,axis='y')
        axes[0].legend(frameon=False,fontsize=8)
    fig.suptitle('EV-07I · matched numerical controls · energy-resolved emission')
    fig.savefig(out/'group-convergence.png',dpi=150)
    plt.close(fig)

def launch_plot(out):
    path=out/'impacts.csv'
    if not path.exists():return
    rows=[x for x in read_rows(path) if int(x['gap_nm'])==5 and x['case']=='pair'
          and x['law']=='energy_resolved' and int(x['groups'])==8
          and int(x['mesh'])==32 and int(x['angular_groups'])==12]
    if not rows:return
    qmax=max(float(r['flux_na']) for r in rows)
    fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained',sharey=True)
    for a,method,color in zip(ax,METHODS,('#1976b8','#dc7426')):
        r=[x for x in rows if x['quadrature']==method]
        if not r:continue
        s=np.array([float(x['s_nm']) for x in r]);q=np.array([float(x['flux_na']) for x in r])
        alpha=np.array([float(x['angle_rad']) for x in r])
        degrees=np.mod(alpha,2*np.pi)*180/np.pi
        degrees[np.isclose(degrees,360.,atol=1e-8)]=0.
        a.scatter(s,degrees,s=6+180*q/qmax,
                  c=color,alpha=.72,edgecolor='none')
        a.set(xlabel='Meridional arc (nm)',ylabel='Launch azimuth (degrees)',
              xlim=(0,9.5),ylim=(-15,375),title=method+' · 8 × 12 groups')
        a.set_yticks([0,90,180,270,360]);a.grid(alpha=.2)
    fig.suptitle('EV-07I · 5 nm opposing patches · marker size scaled by group current')
    fig.savefig(out/'launch-quadrature.png',dpi=150)
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('directory',type=Path);p.add_argument('--refinement',type=Path);a=p.parse_args()
    out=a.directory;campaign=json.loads((out/'manifest.json').read_text())['campaign']
    rows={key(r):r for r in read_rows(out/'raw.csv')}
    gs=acceptance(rows,campaign)
    if a.refinement:
        base_manifest=json.loads((out/'manifest.json').read_text())
        extra_manifest=json.loads((a.refinement/'manifest.json').read_text())
        if base_manifest['signature']!=extra_manifest['signature']:
            raise ValueError('incompatible pilot/refinement inputs')
        raw=a.refinement/'raw.csv'
        if raw.exists():
            for r in read_rows(raw):
                k=key(r)
                if k in rows:raise ValueError('duplicate refinement configuration')
                rows[k]=r
        m=(5,'pair','energy_resolved')
        for method in METHODS:
            gs.append(gate(rows,m,method,'groups_extended',(6,8,12),
                           [(*m,method,g,32,12) for g in (6,8,12)]))
        gs.append(gate(rows,m,'adaptive','mesh',(24,32,48),
                       [(*m,'adaptive',8,n,12) for n in (24,32,48)]))
        gs.append(gate(rows,m,'adaptive','angular_groups',(8,12,24),
                       [(*m,'adaptive',8,32,n) for n in (8,12,24)]))
    write_rows(out/'acceptance.csv',gs)
    transitions=[]
    for r in gs:
        model=(int(r['gap_nm']),r['case'],r['law'])
        method=r['quadrature'];levels=tuple(map(int,r['levels'].split(';')))
        groups=8 if campaign=='pilot' else 6
        if r['study']=='mesh':ks=[(*model,method,groups,n,12) for n in levels]
        elif r['study']=='angular_groups':ks=[(*model,method,groups,32,a) for a in levels]
        else:ks=[(*model,method,n,32,12) for n in levels]
        for j,(ka,kb) in enumerate(zip(ks,ks[1:])):
            aa,bb=rows.get(ka),rows.get(kb)
            d=dict(gap_nm=model[0],case=model[1],law=model[2],quadrature=method,
                   study=r['study'],from_level=levels[j],to_level=levels[j+1],status='missing_or_invalid')
            if aa is not None and bb is not None and valid(aa) and valid(bb):
                d.update(difference(aa,bb),status='ok')
            transitions.append(d)
    write_rows(out/'acceptance-transitions.csv',transitions)
    plot(rows,out)
    launch_plot(out)
    print(json.dumps({status:sum(r['status']==status for r in gs) for status in sorted(set(r['status'] for r in gs))},indent=2))
if __name__=='__main__':main()
