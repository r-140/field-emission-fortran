"""Verify live benchmark measurements and replay the archived B.6 probe."""
from collections import Counter
from dataclasses import asdict
import json
import math
from statistics import median

import numpy as np
from mv08b import read
from mv08b_report import write
from mv08b2_report import select
from mv08b5_report import require
from mv08b6 import ARCHIVE as PRIOR, design, job, LIMIT, LAWS, voltage
from mv08b6_report import validate
from mv09a import MODES, MATERIALS, MARGIN, gate, residual_limits
from mv09a_benchmark import cases, schedule


def classify(solver,actual,tolerance=LIMIT):
    within=abs(actual)<=tolerance
    if solver=='laplace':
        return 'true_accept' if within else 'false_accept'
    if solver=='poisson':
        return 'false_reject' if within else 'true_reject'
    raise ValueError('missing solver')


def probe_fields(r):
    return dict(probe_status=r['probe_status'],
                probe_laplace_na=float(r['probe_laplace_na']),
                probe_current_na=float(r['probe_current_na']))


def replay(prior,tolerance=LIMIT):
    validate(prior,[job(c,l) for c in design() for l in LAWS])
    for r in prior:
        if r['study']=='anchor':
            continue
        if r['status']!='ok' or r['probe_status']!='ok':
            raise ValueError('unresolved B.6 input')
        # Decide first. Only the subsequent score sees the Poisson current.
        reason,estimate=gate(probe_fields(r),tolerance)
        solver='laplace' if reason=='within_limit' else 'poisson'
        actual=float(r['laplace_current_na'])/float(r['poisson_current_na'])-1
        yield dict(run_id=r['run_id'],law=r['law'],tolerance=tolerance,reason=reason,selected=solver,
                   estimate=estimate,actual_excess=actual,outcome=classify(solver,actual,tolerance),
                   selected_error=actual if solver=='laplace' else 0.)


def audit(rows):
    expected=list(schedule())
    if len(rows)!=len(expected):
        raise ValueError('incomplete timing series')
    for r,(trial,i,block,c,slot,mode) in zip(rows,expected):
        fields=dict(trial=trial,case_id=i,block=block,slot=slot,mode=mode,**asdict(c),
                    phi_ev=MATERIALS[c.metal],tolerance=LIMIT,
                    voltage_v=voltage(c.radius_nm,c.gap_nm,c.field_v_nm))
        for k,value in fields.items():
            if isinstance(value,str):
                if r[k]!=value:
                    raise ValueError('mismatched '+k)
            else:
                require(r[k],value)
        if r['status']!='ok':
            raise ValueError('unresolved benchmark result')
        elapsed,setup,probe,current=[float(r[k]) for k in ('elapsed_s','setup_s','probe_s','current_na')]
        if not (math.isfinite(elapsed) and math.isfinite(current) and current>0 and
                0<setup<=elapsed and 0<=probe<=elapsed-setup+1e-9):
            raise ValueError('invalid timing or current')
        if r['selected']=='poisson':
            for k,limit in residual_limits(float(r['voltage_v'])).items():
                if not 0<=float(r[k])<=limit:
                    raise ValueError('invalid '+k)
        if mode=='auto' and c.eligible():
            if probe<=0 or r['probe_status']!='ok':
                raise ValueError('missing live probe')
            reason,estimate=gate(probe_fields(r),LIMIT)
            # The two currents and the ratio are rounded independently
            # to 12 significant digits. Subtraction loses relative precision.
            if not math.isclose(float(r['estimate']),estimate,rel_tol=1e-10,abs_tol=2e-11):
                raise ValueError('inconsistent probe ratio')
            selected='laplace' if reason=='within_limit' else 'poisson'
        else:
            if probe!=0 or r.get('probe_status') or r['estimate']:
                raise ValueError('unexpected probe')
            selected='poisson' if mode=='auto' else mode
            reason='unvalidated_case' if mode=='auto' else 'forced'
        if r['reason']!=reason or r['selected']!=selected:
            raise ValueError('incorrect selection')
        if (selected=='poisson' and int(r['iterations'])<=0 or
                selected=='laplace' and int(r['iterations'])!=0):
            raise ValueError('inconsistent iteration count')


def timing(rows,prior):
    audit(rows)
    for i,(block,c) in enumerate(cases()):
        group=[r for r in rows if int(r['case_id'])==i]
        l,p,a=[select(group,trial=0,mode=m) for m in MODES]
        for r in group:
            baseline=l if r['selected']=='laplace' else p
            require(r['current_na'],baseline['current_na'],1e-7)
            if r.get('probe_status')=='ok':
                require(r['probe_laplace_na'],l['current_na'],1e-7)
            if r['mode']=='auto' and r['reason']!=a['reason']:
                raise ValueError('non-repeatable selection')
        if block in ('anchor','boundary'):
            old=select(prior,radius_nm=c.radius_nm,gap_nm=c.gap_nm,law=c.law,metal=c.metal,
                       nominal_first_ring_v_nm=c.field_v_nm)
            require(old['laplace_current_na'],l['current_na'],1e-6)
            require(old['poisson_current_na'],p['current_na'],1e-6)
            require(old['probe_current_na'],a['probe_current_na'],1e-6)
        ratio=float(l['current_na'])/float(p['current_na'])-1
        selected_error=float(a['current_na'])/float(p['current_na'])-1
        row=dict(case_id=i,block=block,**asdict(c),selected=a['selected'],reason=a['reason'],
                 estimate=a['estimate'],actual_excess=ratio,selected_error=selected_error,
                 outcome=classify(a['selected'],ratio))
        for mode in MODES:
            subset=[r for r in group if r['mode']==mode]
            times=[float(r['elapsed_s']) for r in subset]
            row[mode+'_na']=float(subset[0]['current_na'])
            row[mode+'_s']=median(times)
            row[mode+'_min_s']=min(times)
            row[mode+'_max_s']=max(times)
        row['auto_setup_s']=median(float(r['setup_s']) for r in group if r['mode']=='auto')
        row['auto_probe_s']=median(float(r['probe_s']) for r in group if r['mode']=='auto')
        row['speedup']=row['poisson_s']/row['auto_s']
        yield row


def totals(data):
    def group(subset):
        a=sum(r['auto_s'] for r in subset)
        p=sum(r['poisson_s'] for r in subset)
        return dict(cases=len(subset),auto_s=a,poisson_s=p,speedup=p/a,saved_fraction=1-a/p)
    return dict(all=group(data),laplace=group([r for r in data if r['selected']=='laplace']),
                fallback=group([r for r in data if r['selected']=='poisson']),
                attempted_fallback=group([r for r in data if r['selected']=='poisson'
                                          and r['auto_probe_s']>0]))


def draw(out,data):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    names=dict(fn='FN',planar_mg='Planar MG',curved_mg='Curved MG',energy_resolved='ER')
    labels=[f"{names[r['law']]}   {r['metal']}   {r['radius_nm']:g} / {r['gap_nm']:g} / {r['field_v_nm']:g}"
            for r in data]
    fig,(left,right)=plt.subplots(1,2,figsize=(11.4,6.6),sharey=True,
                                 gridspec_kw={'width_ratios':[1.8,1]},layout='constrained')
    routes={'laplace':'#008169','poisson':'#b45320'}
    colors={'laplace':'#a2acba','poisson':'#293d66'}
    for i,r in enumerate(data):
        color=routes[r['selected']]
        for mode,delta in zip(MODES,(-.21,0,.21)):
            col=color if mode=='auto' else colors[mode]
            left.plot([r[mode+'_min_s'],r[mode+'_max_s']],[i+delta]*2,color=col,lw=1.5)
            left.scatter(r[mode+'_s'],i+delta,color=col,s=26,marker='D' if mode=='auto' else 'o')
        right.plot([1,r['speedup']],[i,i],color=color,lw=2.2)
        right.scatter(r['speedup'],i,color=color,s=32)
        right.annotate(f"{r['speedup']:.2f}×",(r['speedup'],i),xytext=(7,-3),
                       textcoords='offset points',fontsize=9)
    for ax in (left,right):
        ax.grid(axis='x',alpha=.15)
        ax.set_axisbelow(True)
        ax.spines[['top','right','left']].set_visible(False)
        ax.tick_params(axis='y',length=0,labelsize=9)
        for y in (3.5,6.5,10.5):
            ax.axhline(y,color='#d1d6de',lw=.8)
    left.set_yticks(range(len(labels)),labels)
    left.set_ylim(len(labels)-.45,-.55)
    left.set_xlim(left=0)
    left.set_title('Elapsed time (s)   ·   median and range',fontsize=11)
    right.axvline(1,color='#475569',ls='--',lw=1)
    right.set_xlim(0,max(r['speedup'] for r in data)*1.28)
    right.set_title('Forced Poisson time / auto time',fontsize=11)
    handles=[Line2D([],[],color=c,marker='o',label='Forced '+m.title()) for m,c in colors.items()]
    handles+=[Line2D([],[],color=c,marker='D',label='Auto → '+m.title()) for m,c in routes.items()]
    left.legend(handles=handles,ncol=2,fontsize=8,loc='upper right',frameon=False)
    fig.suptitle('MV-09A   /   Vacuum solver selection at fixed emission law',fontsize=14)
    fig.supxlabel('Row labels show law, material, radius (nm) / gap (nm) / nominal field (V/nm).   A ratio above 1 favours auto.',
                  fontsize=9)
    fig.savefig(out/'timing.png',dpi=165)
    plt.close(fig)


def report(base,out):
    prior=read(PRIOR/'runs.csv')
    rows=read(base/'runs.csv')
    data=list(timing(rows,prior))
    reused=list(replay(prior))
    summary=dict(tolerance=LIMIT,reserve=MARGIN,measurements=len(rows),
                 time_by_route=totals(data),live=dict(Counter(r['outcome'] for r in data)),
                 reasons=dict(Counter(r['reason'] for r in data)),
                 max_live_error=max(abs(r['selected_error']) for r in data),
                 replay=dict(Counter(r['outcome'] for r in reused)),
                 max_replay_error=max(abs(r['selected_error']) for r in reused))
    out.mkdir(parents=True,exist_ok=True)
    write(out/'timing.csv',data)
    write(out/'replay.csv',reused)
    sweep=[]
    for tol in (.01,.02,LIMIT):
        rows_at_limit=list(replay(prior,tol)) if tol!=LIMIT else reused
        counts=Counter(r['outcome'] for r in rows_at_limit)
        sweep.append(dict(tolerance=tol,true_accept=counts['true_accept'],
                          false_accept=counts['false_accept'],true_reject=counts['true_reject'],
                          false_reject=counts['false_reject'],
                          max_error=max(abs(r['selected_error']) for r in rows_at_limit)))
    write(out/'tolerances.csv',sweep)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    draw(out,data)
    print(summary)
    return summary
