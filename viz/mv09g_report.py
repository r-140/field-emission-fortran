"""Audit sparse transfer without feeding held-out values to the frozen rule."""
import json
from collections import Counter

from mv08b import read
from mv08b_report import write
from mv08b5_report import require
from mv09b import REFERENCE
from mv09d_design import LAWS_TESTED
from mv09e_policy import ORDER, REF, METRICS, Limits, screen
from mv09e_report import audit_grid, values_for, label
from mv09f_policy import choose
from mv09f_report import G_LIMITS
from mv09f_sweep import PLANS, support
from mv09g_sweep import (CASES, H, LEVELS, PILOT, CENTERS, TIGHT_CASES,
                          TIGHT, TIGHT_CENTERS, TIGHT_GRID)

PLANS_TESTED=('center','high','center_high','ends','dense')


def centers_for(plan):
    # Reuse MV-09F's normalized positions: ±2 there maps to ±4 here.
    # The derivative stencil still spans exactly two MV-09G grid steps.
    return tuple(2*j for j in PLANS[plan])


def prepare(name,plan,raw):
    centers=centers_for(plan)
    grid=support(centers)
    rows=audit_grid(name,raw,grid,cases=CASES)
    vals=values_for(rows,H,grid,centers)
    checks={(key,j/2):screen(vals,key,j) for key in ORDER for j in centers}
    return checks,vals


def sparse_selection(name,raw):
    checks,_=prepare(name,'center_high',raw)
    return choose('center_high',checks,Limits(CASES[name][2]))


def controls_for(name,raw):
    levels={'tight':TIGHT}
    keys=(REF,(REFERENCE,'laplace'))
    rows=audit_grid(name,raw,TIGHT_GRID,cases=TIGHT_CASES,levels=levels,laws=(REFERENCE,))
    values=values_for(rows,H/2,TIGHT_GRID,TIGHT_CENTERS,levels=levels,branches=keys)
    return {(key,j):values['tight',key,2*j] for key in keys for j in CENTERS}


def relative(a,b,k):
    return a[k]/b[k]-1


def diagnostic_rows(name,full,values,tight):
    for j in CENTERS:
        independent=tight[REF,j]
        require(values['standard',REF,j]['voltage_v'],independent['voltage_v'])
        # Current reduction at fixed ER law isolates the vacuum contribution.
        lap=tight[(REFERENCE,'laplace'),j]
        suppression=1-independent['i']/lap['i']
        for key in ORDER:
            r=dict(study=name,step=j,pilot=j in PILOT,branch=label(key),
                   voltage_v=independent['voltage_v'],suppression=suppression,
                   tight_step_change=independent['step_change'])
            for k in METRICS:
                r['tight_'+k]=independent[k]
                r['standard_'+k]=values['standard',key,j][k]
                r['error_'+k]=relative(values['standard',key,j],independent,k)
                r['fine_error_'+k]=relative(values['fine',key,j],independent,k)
                r['score_'+k]=full[key,j/2][k]
            yield r


def evaluate_choice(name,plan,checks,full,values,tight,limits):
    key=choose(plan,checks,limits)
    result=dict(study=name,plan=plan,g_limit=limits.g,i_limit=limits.i,rms_limit=limits.rms,
                selected=label(key),dense=label(choose('dense',full,limits)),
                reference_solves=len(LEVELS)*len(support(centers_for(plan))))
    if key is None:
        return dict(result,status='unresolved',miss=None,tight_failure=None)
    sampled=centers_for(plan)
    misses=[]
    failures=[]
    for k in METRICS:
        threshold=getattr(limits,k)
        scores={j:full[key,j/2][k] for j in CENTERS}
        direct={j:abs(relative(values['standard',key,j],tight[REF,j],k)) for j in CENTERS}
        for j in CENTERS:
            if j not in sampled and max(scores[j],full[REF,j/2][k])>threshold:
                misses.append(f'{k}@{j}')
            if direct[j]>threshold:
                failures.append(f'{k}@{j}')
        result['screen_max_'+k]=max(scores.values())
        result['screen_peak_'+k]=max(scores,key=scores.get)
        result['screen_gap_'+k]=max(scores.values())-max(scores[j] for j in sampled)
        result['tight_max_'+k]=max(direct.values())
        result['tight_peak_'+k]=max(direct,key=direct.get)
        result['tight_gap_'+k]=max(direct.values())-max(direct[j] for j in sampled)
    return dict(result,status='failed' if misses or failures else 'passed',
                miss=bool(misses),tight_failure=bool(failures),
                missed_screens=' '.join(misses),tight_violations=' '.join(failures))


def analyze(raw,controls):
    if (len(raw)!=len(CASES)*len(LEVELS)*len(LAWS_TESTED)*len(support(CENTERS))
            or len(controls)!=len(CASES)*len(TIGHT_GRID)):
        raise ValueError('incomplete campaign')
    if centers_for('center_high')!=PILOT or centers_for('dense')!=CENTERS:
        raise ValueError('changed sampling plan')
    main,stress,diagnostics=[],[],[]
    for name,(_,_,tol) in CASES.items():
        block=[r for r in raw if r['study']==name]
        # The trial plans see only their own rows. No third-grid values
        # participate in any decision, including the dense comparison.
        plans={}
        for plan in PLANS_TESTED:
            grid=support(centers_for(plan))
            selected=[r for r in block if float(r['step']) in grid]
            plans[plan]=prepare(name,plan,selected)
        full,values=plans['dense']
        tight=controls_for(name,controls)
        diagnostics.extend(diagnostic_rows(name,full,values,tight))
        for plan,(checks,_) in plans.items():
            main.append(evaluate_choice(name,plan,checks,full,values,tight,Limits(tol)))
            for g in G_LIMITS:
                r=evaluate_choice(name,plan,checks,full,values,tight,Limits(tol,g))
                stress.append({k:r.get(k) for k in ('study','plan','g_limit','selected','dense',
                               'status','miss','tight_failure','missed_screens','tight_violations')})
    return main,stress,diagnostics


def stats(rows):
    resolved=[r for r in rows if r['status']!='unresolved']
    return dict(total=len(rows),unresolved=len(rows)-len(resolved),
                screen_misses=sum(r['miss'] for r in resolved),
                tight_failures=sum(r['tight_failure'] for r in resolved),
                changed_vs_dense=sum(r['selected']!=r['dense'] for r in rows),
                selections=dict(Counter(r['selected'] for r in rows)))


def report(base,out):
    main,stress,diag=analyze(read(base/'stencils.csv'),read(base/'controls.csv'))
    totals={plan:dict(defaults=stats([r for r in main if r['plan']==plan]),
                      sensitivity=stats([r for r in stress if r['plan']==plan]))
            for plan in PLANS_TESTED}
    out.mkdir(parents=True,exist_ok=True)
    for filename,data in [('intervals',main),('sensitivity',stress),('diagnostics',diag)]:
        write(out/(filename+'.csv'),data)
    (out/'summary.json').write_text(json.dumps(totals,indent=2,allow_nan=False)+'\n')
    print(totals['center_high'])
    plot(out/'transfer.png',diag,main)
    return totals


def plot(path,diag,main,ru=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter
    import math
    fig,(left,right)=plt.subplots(1,2,figsize=(11.8,5.1))
    colors=['#aa4323','#256b95','#aa7416','#007561']
    for (name,(p,_,_)),color in zip(CASES.items(),colors):
        rows=[r for r in diag if r['study']==name and r['branch']==label(REF)]
        x=[100*math.expm1(H*r['step']) for r in rows]
        legend=f'{p.metal}   ({p.gap_nm:g} '+('нм' if ru else 'nm')+')'
        left.plot(x,[100*r['suppression'] for r in rows],'-o',color=color,
                  lw=2,ms=4,label=legend)
        selected=next(r['selected'] for r in main if r['study']==name and r['plan']=='center_high')
        curve=[r for r in diag if r['study']==name and r['branch']==selected]
        if curve:
            right.plot(x,[100*r['error_g'] for r in curve],'-o',color=color,lw=2,ms=4)
    left.set_yscale('log')
    left.yaxis.set_major_formatter(FuncFormatter(lambda y,_:f'{y:g}'))
    left.set_title('Влияние пространственного заряда' if ru else 'Space-charge suppression')
    left.set_ylabel('Снижение тока ER, %' if ru else 'Reduction in ER current (%)')
    right.set_title('Проверка выбранной пары' if ru else 'Frozen pair vs refined reference')
    right.set_ylabel('Отклонение dI/dV, %' if ru else 'Signed conductance error (%)')
    right.axhline(0,color='#687784',lw=.8)
    for ax in (left,right):
        for j in PILOT:
            ax.axvline(100*math.expm1(j*H),color='#657384',lw=1,ls='--',zorder=0)
        ax.set_xlabel('Отклонение напряжения от центрального, %' if ru else 'Voltage relative to center (% change)')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(alpha=.14)
    fig.legend(*left.get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False)
    fig.suptitle('MV-09G   /   Проверка по двум напряжениям' if ru else
                 'MV-09G   /   Transfer of the two-center rule',fontsize=15)
    fig.text(.5,.103,'Штрихами отмечены две точки выбора модели. В скобках указан зазор.' if ru
             else 'Dashed lines mark the two selection centers. Parentheses give the gap.',ha='center',fontsize=10)
    fig.tight_layout(rect=(0,.14,1,.97))
    fig.savefig(path,dpi=165)
    plt.close(fig)
