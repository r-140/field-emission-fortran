"""Audit same-solver law comparisons and time the MV-09B selector."""
from dataclasses import asdict
import json
from statistics import median

import numpy as np
from mv08b import read, LAWS
from mv08b_report import write, positive
from mv08b2_report import select
from mv08b5_report import require
from mv08b6 import ARCHIVE as PRIOR, design, job, voltage
from mv08b6_report import validate
from mv09a import residual_limits
from mv09b import choose, CURVED, MATERIALS, REFERENCE, SOLVERS, LIMIT, RESERVE, Point
from mv09b_benchmark import POINTS, TOLS, schedule


def match(row,**expected):
    for k,value in expected.items():
        if isinstance(value,str):
            if row[k]!=value:
                raise ValueError(f'wrong {k}')
        else:
            require(row[k],value)


def comparison(block,point,solver,currents,estimate):
    if any(positive(currents[k]) is None for k in LAWS):
        raise ValueError('incomplete comparison')
    row=dict(block=block,**asdict(point),solver=solver,estimate=estimate)
    for law in LAWS:
        row[law+'_na']=float(currents[law])
        row[law+'_error']=float(currents[law])/float(currents[REFERENCE])-1
    return row


def replay(prior,probes):
    validate(prior,[job(c,l) for c in design() for l in LAWS])
    if len(probes)!=len(list(design())):
        raise ValueError('incomplete probes')
    for block,r,d,m,f in design():
        point=Point(r,d,m,f)
        q=select(probes,study=block,**asdict(point))
        match(q,phi_ev=MATERIALS[m],voltage_v=voltage(r,d,f))
        if not np.isfinite(float(q['estimate'])):
            raise ValueError('invalid probe')
        matched={l:select(prior,run_id=job((block,r,d,m,f),l)['run_id']) for l in LAWS}
        if any(row['status']!='ok' for row in matched.values()):
            raise ValueError('unresolved reference')
        for s in SOLVERS:
            currents={l:row[s+'_current_na'] for l,row in matched.items()}
            yield comparison(block,point,s,currents,float(q['estimate']))


def decisions(data):
    for row in data:
        for t in TOLS:
            selected,reason=choose(row['estimate'],t)
            acceptable=[l for l in LAWS if abs(row[l+'_error'])<=t]
            yield dict(**{k:row[k] for k in ('block','radius_nm','gap_nm','metal',
                       'field_v_nm','solver','estimate')},tolerance=t,selected=selected,
                       reason=reason,selected_error=row[selected+'_error'],
                       acceptable='|'.join(acceptable),false_accept=selected not in acceptable,
                       missed_shortcut=selected==REFERENCE and len(acceptable)>1)


def audit(rows):
    tasks=list(schedule())
    if len(rows)!=len(tasks):
        raise ValueError('incomplete live series')
    for r,(trial,i,point,solver,law,tol) in zip(rows,tasks):
        match(r,trial=trial,point_id=i,**asdict(point),solver=solver,requested=law,
              tolerance=tol,phi_ev=MATERIALS[point.metal],status='ok',
              voltage_v=voltage(point.radius_nm,point.gap_nm,point.field_v_nm))
        setup,decision,elapsed=[float(r[k]) for k in ('setup_s','selection_s','elapsed_s')]
        if not (positive(r['current_na']) and positive(elapsed) and setup>0 and
                decision>=0 and setup+decision<=elapsed+1e-9):
            raise ValueError('invalid result or timing')
        if solver=='poisson':
            if int(r['iterations'])<1:
                raise ValueError('missing closure')
            for k,limit in residual_limits(float(r['voltage_v'])).items():
                if not 0<=float(r[k])<=limit:
                    raise ValueError('invalid '+k)
        elif int(r['iterations'])!=0:
            raise ValueError('unexpected closure')
        if law=='auto' and tol>LIMIT:
            estimate=float(r['estimate'])
            if not np.isfinite(estimate):
                raise ValueError('invalid estimate')
            selected,reason=choose(estimate,tol)
        else:
            if r['estimate']:
                raise ValueError('unexpected probe')
            selected,reason=(REFERENCE,'strict_tolerance') if law=='auto' else (law,'forced')
        match(r,selected=selected,reason=reason)


def live(rows,prior):
    audit(rows)
    for i,point in enumerate(POINTS):
        estimate=float(select(rows,point_id=i,solver='laplace',trial=0,
                              requested='auto',tolerance=.10)['estimate'])
        for solver in SOLVERS:
            group=[r for r in rows if int(r['point_id'])==i and r['solver']==solver]
            forced={l:float(select(group,trial=0,requested=l)['current_na']) for l in LAWS}
            for r in group:
                require(r['current_na'],forced[r['selected']],1e-7)
                if r['estimate']:
                    require(r['estimate'],estimate)
            if i==0:
                for l in LAWS:
                    old=select(prior,study='anchor',law=l)
                    require(forced[l],old[solver+'_current_na'],1e-6)
            yield comparison('anchor' if i==0 else 'new',point,solver,forced,estimate)


def timings(rows):
    # All repeated cases include model construction and selected-law closure.
    for i,point in enumerate(POINTS):
        group=[r for r in rows if int(r['point_id'])==i and r['solver']=='poisson']
        ref=median(float(r['elapsed_s']) for r in group if r['requested']==REFERENCE)
        curved=median(float(r['elapsed_s']) for r in group if r['requested']==CURVED)
        for t in TOLS:
            subset=[r for r in group if r['requested']=='auto' and float(r['tolerance'])==t]
            times=[float(r['elapsed_s']) for r in subset]
            yield dict(point_id=i,**asdict(point),tolerance=t,selected=subset[0]['selected'],
                       reference_s=ref,forced_curved_s=curved,auto_s=median(times),speedup=ref/median(times),
                       min_s=min(times),max_s=max(times),
                       selection_s=median(float(r['selection_s']) for r in subset))


def summarize(source,table):
    for solver in SOLVERS:
        for t in TOLS:
            group=[r for r in table if r['solver']==solver and r['tolerance']==t]
            yield dict(source=source,solver=solver,tolerance=t,points=len(group),
                       curved=sum(r['selected']==CURVED for r in group),
                       er=sum(r['selected']==REFERENCE for r in group),
                       false_accept=sum(r['false_accept'] for r in group),
                       missed=sum(r['missed_shortcut'] for r in group),
                       max_error=max(abs(r['selected_error']) for r in group))


def draw(out,archive,new,speed):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(left,right)=plt.subplots(1,2,figsize=(11.5,5.1),layout='constrained')
    color=('#00776b','#344e9d')
    for s,c,marker in zip(SOLVERS,color,('o','^')):
        for group,points in [('B.6',archive),('New',[r for r in new if r['block']=='new'])]:
            rows=[r for r in points if r['solver']==s]
            left.scatter([100*r[CURVED+'_error'] for r in rows],
                         [100*r['estimate'] for r in rows],marker=marker,
                         s=38 if group=='B.6' else 88,facecolors=c if group=='B.6' else 'none',
                         edgecolors=c,alpha=.78,label=f'{group} · {s.title()}')
    left.plot([6.7,14.7],[6.7,14.7],lw=1,color='#88919f')
    left.axhline(100*(.1-RESERVE),color='#ad5517',ls='--',lw=1)
    left.axvline(10,color='#ad5517',ls='--',lw=1)
    left.set(xlabel='Curved MG excess in total current (%)',ylabel='First-ring estimate (%)',
             title='10% budget   /   9.8% cutoff',xlim=(6.7,14.7),ylim=(6.7,14.7))
    left.legend(loc='lower right',fontsize=8,frameon=False)
    y=np.arange(len(POINTS))
    for j,(tol,c) in enumerate(zip(TOLS,('#8796aa','#00776b','#344e9d'))):
        subset=[r for r in speed if r['tolerance']==tol]
        right.barh(y+.23*(j-1),[r['speedup'] for r in subset],height=.21,color=c,label=f'{100*tol:g}%')
    right.set_yticks(y,[f'{p.metal}   {p.radius_nm:g} / {p.gap_nm:g} / {p.field_v_nm:g}' for p in POINTS],
                     fontsize=9)
    right.invert_yaxis()
    right.axvline(1,color='#ad5517',ls='--',lw=1)
    right.set(title='Poisson   /   time ratio by budget',xlabel='Forced ER time / auto time')
    right.legend(loc='upper center',bbox_to_anchor=(.5,-.13),ncol=3,frameon=False,fontsize=9)
    for ax in (left,right):
        ax.set_axisbelow(True)
        ax.grid(axis='x',alpha=.15)
        ax.spines[['top','right']].set_visible(False)
    fig.suptitle('MV-09B   /   Choosing an emission law at fixed vacuum solver')
    fig.supxlabel('Right labels show material, radius (nm) / gap (nm) / field (V/nm). Ratios above 1 favour automatic selection.',
                  fontsize=9)
    fig.savefig(out/'selection.png',dpi=165)
    plt.close(fig)


def report(base,out):
    prior=read(PRIOR/'runs.csv')
    archived=list(replay(prior,read(base/'probes.csv')))
    rows=read(base/'runs.csv')
    current=list(live(rows,prior))
    timed=list(timings(rows))
    old=list(decisions(archived))
    fresh=list(decisions(current))
    counts=list(summarize('B.6',old))+list(summarize('live',fresh))
    totals=[]
    for t in TOLS:
        part=[r for r in timed if r['tolerance']==t]
        ref=sum(r['reference_s'] for r in part)
        auto=sum(r['auto_s'] for r in part)
        totals.append(dict(tolerance=t,reference_s=ref,auto_s=auto,speedup=ref/auto,
                           saved_fraction=1-auto/ref))
    stats=dict(live_runs=len(rows),archived_pairs=len(archived),live_pairs=len(current),
               reserve=RESERVE,poisson_times=totals,
               errors={l:[min(abs(r[l+'_error']) for r in archived),
                          max(abs(r[l+'_error']) for r in archived)] for l in LAWS if l!=REFERENCE})
    out.mkdir(parents=True,exist_ok=True)
    write(out/'archive_comparison.csv',archived)
    write(out/'live_comparison.csv',current)
    write(out/'archive_choices.csv',old)
    write(out/'live_choices.csv',fresh)
    write(out/'accuracy.csv',counts)
    write(out/'timing.csv',timed)
    (out/'summary.json').write_text(json.dumps(stats,indent=2,allow_nan=False)+'\n')
    draw(out,archived,current,timed)
    print(stats)
    return stats
