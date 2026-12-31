"""Audit the archived holdout without fitting or modifying the MV-09C policy."""
from collections import Counter
import json
import math
from statistics import median

from mv08b import read, LAWS
from mv08b_report import write, positive, SOLVERS
from mv08b2_report import select
from mv08b5_report import require
from mv08b6 import ASPECT, LIMIT, MATERIALS, voltage
from mv09a import gate, MARGIN, residual_limits
from mv09a_report import probe_fields
from mv09b import choose, CURVED, REFERENCE, RESERVE
from mv09b_report import match
from mv09c import TOLS, combined, remaining
from mv09c_report import derivative
from mv09c_sweep import H, STEPS
from mv09d_design import (BRACKETS, G_LIMIT, HOLDOUT, LAWS_TESTED, PHI, RMS_LIMIT,
                          design)
from mv09d_sweep import LEVELS, requests

REF=(REFERENCE,'poisson')
METRICS=('current_na','conductance_na_v','spot_rms_nm')


def bounds(row,limits):
    for k,b in limits.items():
        if not 0<=float(row[k])<=b:
            raise ValueError('bad residual '+k)


def replay_choice(row,tol):
    probe=float(row['law_estimate']) if tol>LIMIT else None
    law,why=choose(probe,tol)
    a=probe+RESERVE if law==CURVED else 0.
    budget=remaining(tol,a)
    reason,excess=gate(probe_fields(row),budget) if budget>MARGIN else ('tight_tolerance',None)
    solver='laplace' if reason=='within_limit' else 'poisson'
    b=excess+MARGIN if solver=='laplace' else 0.
    match(row,law=law,solver=solver,law_reason=why,solver_reason=reason,
          solver_budget=budget)
    return a,b,excess


def check_refinement(rows,raw,index,models):
    if len(rows)!=2*len(BRACKETS):
        raise ValueError('incomplete refined probe study')
    for test,(_,_,_,_,_,tol) in BRACKETS.items():
        for side in ('low','high'):
            name=test+'_'+side
            trial=index[name,'trial',tol,0]
            r=select(rows,study=name)
            forced=select(raw,study=name,level='fine',law=r['law'],step=0)
            match(r,tolerance=tol,mesh=LEVELS['fine'].mesh,groups=LEVELS['fine'].groups,
                  voltage_v=float(trial['voltage_v']),field_v_nm=float(forced['laplace_first_ring_v_nm']))
            replay_choice(r,tol)
            base=models[name,'standard',*REF]
            fine=models[name,'fine',*REF]
            i,g,rms=errors(fine,base)
            yield dict(study=name,tolerance=tol,law=r['law'],solver=r['solver'],
                       changed=(trial['law'],trial['solver'])!=(r['law'],r['solver']),
                       reference_i_shift=i,reference_g_shift=g,reference_rms_shift=rms)


def audit_branch(row,p,mode,tol,step):
    f=p.field_v_nm*math.exp(step*H)
    match(row,requested_law='auto',requested_solver='auto',scope='total_vs_er_poisson',
          field_v_nm=f,radius_nm=p.radius_nm,gap_nm=p.gap_nm,metal=p.metal)
    if not positive(row['elapsed_s']):
        raise ValueError('missing runtime')
    if mode=='guarded' and p.metal not in MATERIALS:
        match(row,status='unsupported',current_na='',law='none',solver='none',
              law_reason='outside_scope',solver_reason='outside_scope')
        return
    v=voltage(p.radius_nm,p.gap_nm,p.field_v_nm)*math.exp(step*H)
    match(row,status='ok',voltage_v=v,phi_ev=PHI[p.metal])
    if not positive(row['current_na']):
        raise ValueError('invalid current')
    if mode=='guarded':
        match(row,law=REFERENCE,solver='poisson',law_reason='unvalidated_case',
              solver_reason='unvalidated_case',joint_estimate=0.)
    else:
        a,b,excess=replay_choice(row,tol)
        match(row,law_cost=a,solver_cost=b)
        if excess is not None and not math.isclose(float(row['estimate']),excess,abs_tol=2e-11):
            raise ValueError('inconsistent vacuum probe')
        cost=combined(a,b)
        if cost>tol+1e-12 or not math.isclose(float(row['joint_estimate']),cost,abs_tol=2e-11):
            raise ValueError('joint estimate mismatch')
    if row['solver']=='poisson':
        bounds(row,residual_limits(v))
    elif int(row['iterations']):
        raise ValueError('closure in Laplace branch')


def audit_decisions(rows,points):
    if len(rows)!=sum(len(list(requests(n))) for n in points):
        raise ValueError('incomplete decisions')
    index={}
    for name,p in points.items():
        if p.eligible() or any(p.case(law).eligible() for law in LAWS):
            raise ValueError('overlap with earlier policy inputs')
        for mode,tol,step in requests(name):
            r=select(rows,study=name,mode=mode,tolerance=tol,step=step)
            audit_branch(r,p,mode,tol,step)
            index[name,mode,tol,step]=r
    return index


def fixed(rows,points):
    result={}
    expected=0
    for name,p in points.items():
        v=voltage(p.radius_nm,p.gap_nm,p.field_v_nm)
        for level,c in LEVELS.items():
            if name in HOLDOUT and level=='fine':
                continue
            block=[r for r in rows if r['study']==name and r['level']==level]
            for law in LAWS_TESTED:
                raw={j:select(block,law=law,step=j) for j in STEPS}
                expected+=len(raw)
                for j,r in raw.items():
                    bias=v*math.exp(j*H)
                    match(r,**vars(c),status='ok',laplace_status='ok',poisson_status='ok',
                          voltage_v=bias,vacuum_v=bias,gap_nm=p.gap_nm,radius_nm=p.radius_nm,
                          method='gauss',bias_condition='fixed_vacuum',metal=p.metal,
                          height_nm=ASPECT*p.radius_nm,phi_ev=PHI[p.metal],
                          bias_log_offset=j*H,nominal_first_ring_v_nm=p.field_v_nm*math.exp(j*H))
                    limits=residual_limits(bias)
                    limits.update(charge_residual=c.tolerance,flight_residual=c.tolerance,
                                  current_residual=c.tolerance,max_moment_residual=1e-10,
                                  laplace_energy_error_v=5e-5*bias,laplace_boundary_residual_v=1e-8,
                                  laplace_uncovered_fraction=.005,poisson_uncovered_fraction=.005)
                    bounds(r,limits)
                    require(r['poisson_na'],r['poisson_current_na'])
                    for s in SOLVERS:
                        if not positive(r[s+'_current_na']) or not positive(r[s+'_spot_rms_nm']):
                            raise ValueError('invalid observable')
                for s in SOLVERS:
                    currents={j:float(r[s+'_current_na']) for j,r in raw.items()}
                    slope,change=derivative(currents,v)
                    result[name,level,law,s]=dict(current_na=currents[0],conductance_na_v=slope,
                        spot_rms_nm=float(raw[0][s+'_spot_rms_nm']),step_change=change,
                        currents=currents,voltage_v=v)
    if len(rows)!=expected:
        raise ValueError('surplus stencils')
    return result


def errors(m,ref):
    return tuple(m[k]/ref[k]-1 for k in METRICS)


def score(points,index,models):
    for name in points:
        for level in LEVELS:
            if name in HOLDOUT and level=='fine':
                continue
            ref=models[name,level,*REF]
            for tol in TOLS:
                trial=index[name,'trial',tol,0]
                law,s=trial['law'],trial['solver']
                shortcut=(law,s)!=REF
                model=models[name,level,law,s]
                i,g,r=errors(model,ref)
                # Compare the live current with the independently tightened
                # closure. Fine rows reuse the label only, at identical V.
                if level=='standard':
                    actual=float(trial['current_na'])/ref['current_na']-1
                else:
                    actual=i
                guard=index[name,'guarded',tol,0]
                if level=='standard':
                    require(trial['current_na'],model['current_na'],3e-4)
                    if guard['status']=='ok':
                        require(guard['current_na'],ref['current_na'],3e-4)
                charged=models[name,level,law,'poisson']['current_na']
                law_error=charged/ref['current_na']-1
                vacuum_error=model['current_na']/charged-1
                yield dict(study=name,sample='holdout' if name in HOLDOUT else 'boundary',
                           level=level,tolerance=tol,law=law,solver=s,shortcut=shortcut,
                           guard=guard['status'],law_reason=trial['law_reason'],
                           solver_reason=trial['solver_reason'],estimate=float(trial['joint_estimate']),
                           law_error=law_error,vacuum_error=vacuum_error,
                           current_error=actual,fixed_current_error=i,conductance_error=g,rms_error=r,
                           false_current=shortcut and abs(actual)>tol,miss_g=abs(g)>G_LIMIT,
                           miss_rms=abs(r)>RMS_LIMIT,
                           miss_any=abs(actual)>tol or abs(g)>G_LIMIT or abs(r)>RMS_LIMIT,
                           reference_na=ref['current_na'],reference_na_v=ref['conductance_na_v'],
                           reference_rms_nm=ref['spot_rms_nm'])


def transitions(index,models):
    # The mixed central difference is intentionally signed and may be
    # negative. Richardson extrapolation requires a smooth fixed branch.
    for name,(_,_,_,_,_,tol) in BRACKETS.items():
        for side in ('low','high'):
            label=name+'_'+side
            trial={j:index[label,'trial',tol,j] for j in STEPS}
            keys={j:(d['law'],d['solver']) for j,d in trial.items()}
            ref=models[label,'standard',*REF]
            fixed_m=models[label,'standard',*keys[0]]
            for j,key in keys.items():
                m=models[label,'standard',*key]
                require(trial[j]['current_na'],m['currents'][j],3e-4)
            for step in (1,2):
                v=ref['voltage_v']
                def slope(data):
                    return (data[step]-data[-step])/(2*step*H*v)
                switched=slope({j:models[label,'standard',*key]['currents'][j]
                                for j,key in keys.items()})
                # Transfer the N=32 branch sequence to the refined forced
                # solutions. Only the central probes are rerun on N=48.
                replay=slope({j:models[label,'fine',*key]['currents'][j]
                              for j,key in keys.items()})
                yield dict(study=label,tolerance=tol,log_step=H*step,voltage_v=v,
                           fine_replay_na_v=replay,
                           left='/'.join(keys[-step]),center='/'.join(keys[0]),
                           right='/'.join(keys[step]),switch=keys[-step]!=keys[step],
                           reference_na_v=ref['conductance_na_v'],fixed_na_v=slope(fixed_m['currents']),
                           switched_na_v=switched,switched_error=switched/ref['conductance_na_v']-1,
                           live_na_v=slope({j:float(d['current_na']) for j,d in trial.items()}))


def summarize(index,models,scores):
    guarded=[d for (_,mode,_,step),d in index.items() if mode=='guarded' and step==0]
    trial=[d for (_,mode,_,step),d in index.items() if mode=='trial' and step==0]
    timing={}
    for group,rows in [('guarded_reference',[d for d in guarded if d['status']=='ok']),
                       ('trial_reference',[d for d in trial if (d['law'],d['solver'])==REF]),
                       ('trial_shortcut',[d for d in trial if (d['law'],d['solver'])!=REF])]:
        if rows:
            timing[group]=dict(count=len(rows),median_elapsed_s=median(float(d['elapsed_s']) for d in rows))
    for shortcut,label in [(False,'trial_reference'),(True,'trial_shortcut')]:
        ratios=[]
        for (name,mode,tol,step),r in index.items():
            if step or mode!='trial' or ((r['law'],r['solver'])!=REF)!=shortcut:
                continue
            g=index[name,'guarded',tol,0]
            if g['status']=='ok':
                ratios.append(float(r['elapsed_s'])/float(g['elapsed_s']))
        if ratios:
            timing[label].update(paired_count=len(ratios),median_trial_over_guarded=median(ratios))
    summary=dict(guarded=dict(Counter(d['status'] for d in guarded)),timing=timing,
                 max_step_change=max(m['step_change'] for m in models.values()),groups=[])
    for sample,level in [('holdout','standard'),('boundary','standard'),('boundary','fine')]:
        for tol in TOLS:
            at=[d for d in scores if (d['sample'],d['level'],d['tolerance'])==(sample,level,tol)]
            group=dict(sample=sample,level=level,tolerance=tol,n=len(at),
                       choices=dict(Counter(r['law']+'+'+r['solver'] for r in at)))
            for key in ('shortcut','false_current','miss_g','miss_rms','miss_any'):
                group[key]=sum(r[key] for r in at)
            for key in ('current_error','conductance_error','rms_error'):
                group['max_abs_'+key]=max(abs(r[key]) for r in at)
            summary['groups'].append(group)
    return summary


def plot(path,index,models,ru=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
    for ax,(name,(r,d,metal,_,_,tol)) in zip(axes,BRACKETS.items()):
        data=[]
        for side in ('low','high'):
            label=name+'_'+side
            for j in STEPS:
                row=index[label,'trial',tol,j]
                branch=row['law'],row['solver']
                data.append((float(row['voltage_v']),branch,label,j))
        data.sort()
        v=[x[0] for x in data]
        for key,color in [(data[0][1],'#a34919'),(data[-1][1],'#146084')]:
            values=[models[label,'standard',*key]['currents'][j] for _,_,label,j in data]
            legend=('ER' if key[0]==REFERENCE else ('МГ с кривизной' if ru else 'Curved MG'))
            if ru:
                legend+=' + '+('Лаплас' if key[1]=='laplace' else 'Пуассон')
            else:
                legend+=' + '+key[1].title()
            ax.plot(v,values,color=color,lw=1.6,label=legend)
        chosen=[models[label,'standard',*key]['currents'][j] for _,key,label,j in data]
        ax.plot(v,chosen,'o',color='#18212e',ms=5,label='Выбор алгоритма' if ru else 'Selected')
        ax.set_title(f'{metal}   ·   R = {r:g} '+('нм' if ru else 'nm')+
                     f'   ·   d = {d:g} '+('нм' if ru else 'nm')+f'   ·   {tol:.0%}',fontsize=11)
        ax.set_xlabel('Напряжение, В' if ru else 'Voltage (V)')
        ax.set_ylabel('Ток, нА' if ru else 'Current (nA)')
        ax.grid(alpha=.18)
        ax.spines[['top','right']].set_visible(False)
        ax.legend(loc='upper left',frameon=False,fontsize=9)
    fig.suptitle('MV-09D   /   Скачок тока при смене модели' if ru
                 else 'MV-09D   /   A model switch can introduce a current jump',fontsize=15)
    fig.supxlabel('Линии показывают расчёт с фиксированной парой моделей. Точки показывают выбор при каждом напряжении.'
                 if ru else 'Lines show fixed branches. Dots show the trial choice at each voltage.',fontsize=10)
    fig.savefig(path,dpi=165)
    plt.close(fig)


def report(base,out):
    points=design(read(base/'brackets.csv'))
    index=audit_decisions(read(base/'decisions.csv'),points)
    raw=read(base/'stencils.csv')
    models=fixed(raw,points)
    refinement=list(check_refinement(read(base/'fine_probes.csv'),raw,index,models))
    scores=list(score(points,index,models))
    switches=list(transitions(index,models))
    summary=summarize(index,models,scores)
    summary['refined_choice_changes']=sum(r['changed'] for r in refinement)
    out.mkdir(parents=True,exist_ok=True)
    write(out/'refinement.csv',refinement)
    branches=[dict(study=n,level=l,law=law,solver=s,**{k:v for k,v in m.items() if k!='currents'})
              for (n,l,law,s),m in models.items()]
    for filename,rows in [('branches',branches),('scores',scores),('transitions',switches)]:
        write(out/(filename+'.csv'),rows)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    plot(out/'switching.png',index,models)
    print('Guarded:',summary['guarded'])
    for g in summary['groups']:
        print(g['sample'],g['level'],f"{g['tolerance']:.0%}",'shortcuts',g['shortcut'],
              'current failures',g['false_current'],'G misses',g['miss_g'],'RMS misses',g['miss_rms'])
    return summary
