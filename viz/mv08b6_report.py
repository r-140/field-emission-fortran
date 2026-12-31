"""Audit raw MV-08B.6 pairs before scoring transfer and numerical sensitivity."""
from collections import Counter
import json
import math
import numpy as np

from mv08b import read, LAWS
from mv08b_report import write, model_value, positive, SCORED, SOLVERS
from mv08b2_report import select
from mv08b5 import ARCHIVE as PRIOR
from mv08b5_report import interpolator, require
from mv08b6 import ASPECT, LIMIT, design, job, refine_cases

METHODS=('radius_only','one_step','guarded')
NAMES=('B.5 radius only','One step','One step, 4% cutoff')


def validate(rows,jobs):
    if len(rows)!=len(jobs) or len({j['run_id'] for j in jobs})!=len(jobs):
        raise ValueError('incomplete or duplicate design')
    for j in jobs:
        r=select(rows,run_id=j['run_id'])
        expected={**j,**j['controls']}
        del expected['controls']
        for k,value in expected.items():
            if isinstance(value,str):
                if r[k]!=value:
                    raise ValueError('wrong '+k)
            else:
                require(r[k],value)
        if r['status']!='ok':
            continue
        if r['bias_condition']!='fixed_vacuum':
            raise ValueError('unmatched voltage')
        require(r['vacuum_v'],j['voltage_v'])
        if j['level']=='base':
            require(r['laplace_first_ring_v_nm'],j['nominal_first_ring_v_nm'])
        for solver in SOLVERS:
            if any(model_value(r,solver,m) is None for m in SCORED):
                raise ValueError('invalid reference branch')
            require(r[solver+'_current_na'],float(r[solver+'_collected_na'])+
                    float(r[solver+'_flank_na']))
        require(r['poisson_na'],r['poisson_current_na'])
        tol=expected['tolerance']
        limits=dict(charge_residual=tol,flight_residual=tol,current_residual=tol,
                    position_residual_nm=.01*expected['soft_nm']*tol/2e-4,
                    max_moment_residual=1e-10,energy_error_v=5e-5*j['voltage_v'],
                    laplace_energy_error_v=5e-5*j['voltage_v'],uncovered_fraction=.005,
                    laplace_uncovered_fraction=.005,boundary_residual_v=1e-8,flux_balance=1e-8)
        if r['probe_status']=='ok':
            require(r['probe_laplace_na'],r['laplace_current_na'])
            limits['probe_boundary_v']=1e-8
            for k in ('probe_laplace_na','probe_current_na','probe_charge_electrons',
                      'probe_first_ring_v_nm'):
                if positive(r[k]) is None:
                    raise ValueError('invalid probe '+k)
        for k,limit in limits.items():
            if not 0<=float(r[k])<=limit:
                raise ValueError('invalid '+k)


def frozen_models(prior):
    # No B.6 data, including the anchor, enters these eight fitted curves.
    grid=[r for r in prior if r['study']=='grid']
    return {law:[interpolator(grid,law,s) for s in SOLVERS] for law in LAWS}


def audit(rows,fine,prior):
    validate(rows,[job(c,l) for c in design() for l in LAWS])
    validate(fine,[job(c,l,level) for c,laws,level in refine_cases(rows) for l in laws])
    for law in LAWS:
        a=select(rows,study='anchor',law=law)
        b=select(prior,radius_nm=4,aspect=ASPECT,law=law)
        if a['status']!='ok':
            raise ValueError('anchor failed')
        for s in SOLVERS:
            for m in SCORED:
                require(model_value(a,s,m),model_value(b,s,m),1e-6)


def classify(actual,predicted,limit):
    if actual is None or not math.isfinite(actual):
        return 'unresolved'
    if predicted is None or not math.isfinite(predicted):
        return 'abstain'
    # Ratios at the limit can exceed it by a rounding unit after subtraction.
    within=abs(actual)<=LIMIT+1e-12
    accept=abs(predicted)<=limit+1e-12
    if accept:
        return 'true_accept' if within else 'false_accept'
    return 'false_reject' if within else 'true_reject'


def decision(r,models):
    out={k:r[k] for k in ('run_id','level','study','radius_nm','gap_nm','metal','phi_ev',
                          'nominal_first_ring_v_nm','voltage_v','law','status','probe_status')}
    for k in ('laplace_current_na','poisson_current_na','probe_current_na'):
        out[k]=r.get(k,'')
    actual=probe=None
    if r['status']=='ok':
        actual=float(r['laplace_current_na'])/float(r['poisson_current_na'])-1
    if r['probe_status']=='ok':
        probe=float(r['probe_laplace_na'])/float(r['probe_current_na'])-1
    l,p=[f(float(r['radius_nm']),ASPECT) for f in models[r['law']]]
    radius=l/p-1
    out.update(actual_excess=actual,radius_excess=radius,probe_excess=probe,
               radius_only=classify(actual,radius,LIMIT),
               one_step=classify(actual,probe,LIMIT),guarded=classify(actual,probe,.04))
    return out


def scores(rows):
    test=[r for r in rows if r['study']!='anchor']
    groups=[('all',test)]
    for k in ('law','study','metal'):
        for label in sorted({r[k] for r in test}):
            groups.append((label,[r for r in test if r[k]==label]))
    for label,subset in groups:
        for method in METHODS:
            c=Counter(r[method] for r in subset)
            bad=[abs(r['actual_excess']) for r in subset if r[method]=='false_accept']
            yield dict(subset=label,method=method,pairs=len(subset),unresolved=c['unresolved'],
                       abstain=c['abstain'],true_accept=c['true_accept'],false_accept=len(bad),
                       true_reject=c['true_reject'],false_reject=c['false_reject'],
                       worst_false_accept=max(bad,default=None))


def sensitivity(rows,fine):
    for r in fine:
        base=select(rows,run_id=r['run_id'].rsplit('-',1)[0]+'-base')
        a,b=base['actual_excess'],r['actual_excess']
        shift=flip=None
        if a is not None and b is not None:
            shift=b-a
            flip=classify(b,a,LIMIT) in ('false_accept','false_reject')
        yield dict(run_id=r['run_id'],law=r['law'],level=r['level'],base_excess=a,repeat_excess=b,
                   delta=shift,direct_flip=flip,base_one_step=base['one_step'],
                   repeat_one_step=r['one_step'],base_probe_vs_repeat=classify(b,base['probe_excess'],LIMIT),
                   base_guard_vs_repeat=classify(b,base['probe_excess'],.04))


def contrasts(rows):
    # Matched high-minus-low contrasts on the complete 2^4 block only.
    axes=('radius_nm','gap_nm','phi_ev','nominal_first_ring_v_nm')
    for law in LAWS:
        block=[r for r in rows if r['law']==law and r['study']=='factorial']
        for axis in axes:
            pairs={}
            for r in block:
                key=tuple(float(r[k]) for k in axes if k!=axis)
                pairs.setdefault(key,[]).append((float(r[axis]),r['actual_excess']))
            if len(pairs)!=8 or any(len(p)!=2 for p in pairs.values()):
                raise ValueError('broken factorial block')
            deltas=[]
            for pair in pairs.values():
                (_,lo),(_,hi)=sorted(pair)
                if lo is not None and hi is not None:
                    deltas.append(hi-lo)
            yield dict(law=law,axis=axis,matched=len(deltas),
                       mean_delta=sum(deltas)/8 if len(deltas)==8 else None,
                       min_delta=min(deltas,default=None),max_delta=max(deltas,default=None))


def draw(out,test):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, ScalarFormatter
    valid=[r for r in test if r['actual_excess'] is not None]
    colors=('#5e687d','#c55528','#008272','#2745a2')
    fig,axes=plt.subplots(1,2,figsize=(10.8,5.25),layout='constrained',sharey=True)
    for ax,key,title,method in zip(axes,('radius_excess','probe_excess'),NAMES,METHODS):
        pts=[r for r in valid if r[key] is not None]
        if not pts:
            raise ValueError('no resolved points for plot')
        for law,marker,color,label in zip(LAWS,'os^D',colors,('FN','Planar MG','Curved MG','ER')):
            p=[r for r in pts if r['law']==law]
            ax.scatter([100*r['actual_excess'] for r in p],[100*r[key] for r in p],
                       marker=marker,color=color,alpha=.72,s=27,edgecolors='white',lw=.45,label=label)
        bad=[r for r in pts if r[method]=='false_accept']
        ax.scatter([100*r['actual_excess'] for r in bad],[100*r[key] for r in bad],
                   s=92,facecolors='none',edgecolors='#ba263d',lw=1.3,zorder=4)
        ax.set_xscale('symlog',linthresh=2)
        ax.set_yscale('symlog',linthresh=2)
        for axis in (ax.xaxis,ax.yaxis):
            axis.set_major_locator(FixedLocator([0,1,2,5,10,20,50,100]))
            axis.set_major_formatter(ScalarFormatter())
        ax.axhline(5,color='#5a6576',lw=.9,ls='--')
        ax.axvline(5,color='#5a6576',lw=.9,ls='--')
        ax.set(title=f'{title}   ·   {len(bad)} false accepts',xlabel='Direct Laplace excess (%)')
        ax.grid(alpha=.12)
    levels=[100*r[k] for r in valid for k in ('actual_excess','radius_excess','probe_excess')
            if r[k] is not None]
    low,high=min(-.15,min(levels)*1.1),max(11,max(levels)*1.2)
    for ax in axes:
        ax.plot([low,high],[low,high],lw=1,color='#8b9199',zorder=0)
        ax.set(xlim=(low,high),ylim=(low,high))
    axes[0].set_ylabel('Predicted Laplace excess (%)')
    axes[1].legend(loc='upper left',frameon=False,fontsize=9)
    fig.suptitle('MV-08B.6   /   Transfer of the 5% current criterion')
    fig.supxlabel('Dashed lines mark 5%. Red rings mark false accepts. Scales are linear up to 2%, then logarithmic.',
                  fontsize=9)
    fig.savefig(out/'transfer.png',dpi=165)
    plt.close(fig)


def report(base,out):
    rows=read(base/'runs.csv')
    fine=read(base/'refinements.csv')
    prior=read(PRIOR/'runs.csv')
    audit(rows,fine,prior)
    frozen=frozen_models(prior)
    data=[decision(r,frozen) for r in rows]
    test=[r for r in data if r['study']!='anchor']
    results=list(scores(test))
    changes=list(sensitivity(data,[decision(r,frozen) for r in fine]))
    summary=dict(anchors=len(data)-len(test),transfer_pairs=len(test),refinements=len(fine),
                 repeat_unresolved=sum(r['direct_flip'] is None for r in changes),
                 flips=sum(r['direct_flip'] is True for r in changes),
                 global_scores=results[:len(METHODS)])
    out.mkdir(parents=True,exist_ok=True)
    write(out/'decisions.csv',test)
    write(out/'scores.csv',results)
    write(out/'sensitivity.csv',changes)
    write(out/'contrasts.csv',list(contrasts(data)))
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    draw(out,test)
    print(summary)
    return summary
