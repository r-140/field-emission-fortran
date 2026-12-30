"""Generate fixed-bias hierarchy, independent sensitivity and derivative reports."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from mv08b import BASE, LAWS, STUDIES, ROOT, job_id, read

TOLS=(.01,.05,.10,.20)
# R90 is an additional sampled optical diagnostic; it is deliberately not
# substituted for RMS or used as a continuous, grid-converged spot radius.
METRICS=('current_na','collected_na','first_ring_v_nm','area_nm2','spot_rms_nm',
         'spot_r90_nm','weighted_flight_fs')
SCORED=('current_na','collected_na','first_ring_v_nm','area_nm2','spot_rms_nm')
SOLVERS=('laplace','poisson')


def write(path,rows):
    if not rows:
        path.unlink(missing_ok=True)
        return
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=keys,lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:(json.dumps(v,separators=(',',':')) if isinstance(v,list)
                                else f'{v:.12g}' if isinstance(v,(float,np.floating)) else v)
                             for k,v in row.items()})


def positive(value):
    try:
        x=float(value)
        return x if np.isfinite(x) and x>0 else None
    except (TypeError,ValueError):
        return None


def error(a,b):
    a,b=positive(a),positive(b)
    return a/b-1 if a is not None and b is not None else None


def model_value(row,solver,metric):
    # A resolved Laplace branch may survive a Poisson-domain failure;
    # neither branch is replaced by an old run or by zero.
    if row is None or row.get(solver+'_status')!='ok':
        return None
    return positive(row.get(solver+'_'+metric))


def joined(jobs,rows):
    """Validate checkpoint identity and all physically matching controls."""
    data=[]
    for job in jobs:
        if job['run_id']!=job_id(job):
            raise ValueError('job identity mismatch')
        r=rows.get(job['run_id'])
        if r is None:
            r=dict(status='not_attempted',laplace_status='unknown',poisson_status='unknown')
        else:
            for k in ('run_id','gap_nm','law','voltage_v','nominal_first_ring_v_nm'):
                if r.get(k)!=job[k]:
                    raise ValueError(f'checkpoint metadata mismatch: {k}')
            for k,v in job['controls'].items():
                if r.get(k)!=v:
                    raise ValueError(f'checkpoint controls mismatch: {k}')
        data.append(dict(r,**{k:v for k,v in job.items() if k!='controls'},**job['controls']))
    return data


def select_groups(data):
    groups=defaultdict(dict)
    for r in data:
        if r['study'] not in ('base','high_combined'):
            continue
        key=(r['gap_nm'],r['nominal_first_ring_v_nm'],r['study'])
        if r['law'] in groups[key]:
            raise ValueError('duplicate law in fixed-bias group')
        groups[key][r['law']]=r
    for key,bylaw in groups.items():
        one=next(iter(bylaw.values()))
        for r in bylaw.values():
            if any(r[k]!=one[k] for k in ('voltage_v',*BASE.__dict__)):
                raise ValueError('mismatched fixed-bias solver controls')
        yield key,bylaw


def comparison_rows(data):
    """Both historical models and curved/ER branches, all on the same voltage."""
    rows=[];gates=[];predictions=[]
    for (gap,f,study),bylaw in select_groups(data):
        meta=dict(gap_nm=gap,nominal_first_ring_v_nm=f,study=study,
                  voltage_v=next(iter(bylaw.values()))['voltage_v'],
                  mesh=next(iter(bylaw.values()))['mesh'],
                  reference_scope='curved_semiclassical_fixed_vacuum_not_exact_scattering')
        for metric in METRICS:
            val={(s,l):model_value(bylaw.get(l),s,metric) for s in SOLVERS for l in LAWS}
            predictions.append(dict(meta,metric=metric,**{s+'_'+l:v for (s,l),v in val.items()}))
            # Compare same-law solver effects, same-solver barrier hierarchy,
            # and each candidate to Poisson + energy-resolved.
            paths=[(('laplace',l),('poisson',l)) for l in LAWS]
            paths += [((s,a),(s,b)) for s in SOLVERS for a,b in
                      [('fn','planar_mg'),('planar_mg','curved_mg'),('curved_mg','energy_resolved'),
                       ('planar_mg','energy_resolved'),('fn','energy_resolved')]]
            paths += [(('laplace',l),('poisson','energy_resolved')) for l in LAWS[:-1]]
            unique=list(dict.fromkeys(paths))
            for a,b in unique:
                e=error(val[a],val[b])
                row=dict(meta,metric=metric,candidate='_'.join(a),reference='_'.join(b),
                         candidate_value=val[a],reference_value=val[b],signed_error=e,
                         qualification='sample_only_no_automatic_approval')
                for t in TOLS:
                    row[f'within_{int(t*100)}pct']=None if e is None else abs(e)<=t
                rows.append(row)
            # For each combined Laplace/law shortcut require both paths:
            # L_law -> P_law -> P_ER and L_law -> L_ER -> P_ER.
            # Cancellation is an observed current coincidence, never a pass.
            for l in LAWS[:-1]:
                a,b,c,d=val['laplace',l],val['poisson',l],val['laplace','energy_resolved'],val['poisson','energy_resolved']
                e=[error(a,b),error(b,d),error(a,c),error(c,d),error(a,d)]
                gate=dict(meta,metric=metric,candidate='laplace_'+l,reference='poisson_energy_resolved',
                          vacuum_same_law_error=e[0],barrier_poisson_error=e[1],
                          barrier_laplace_error=e[2],vacuum_ER_error=e[3],combined_error=e[4])
                for t in TOLS:
                    name=f'{int(t*100)}pct'
                    if any(x is None for x in e):
                        gate['screen_'+name]='incomplete'
                        gate['cancellation_'+name]=None
                    else:
                        gate['screen_'+name]='reject_in_screen' if any(abs(x)>t for x in e) else 'observed_pass_unqualified'
                        gate['cancellation_'+name]=bool(abs(e[4])<=t and
                            ((e[0]*e[1]<0 and abs(e[0])>t and abs(e[1])>t) or
                             (e[2]*e[3]<0 and abs(e[2])>t and abs(e[3])>t)))
                gates.append(gate)
    return predictions,rows,gates


def sensitivity_rows(data):
    """One-control-at-a-time observed changes. Never a certified bound."""
    bases={(r['gap_nm'],r['nominal_first_ring_v_nm'],r['law']):r for r in data if r['study']=='base'}
    out=[]
    for r in data:
        if r['study'] not in STUDIES and r['study']!='high_combined':
            continue
        key=(r['gap_nm'],r['nominal_first_ring_v_nm'],r['law'])
        b=bases.get(key)
        if b is None:
            raise ValueError('missing requested baseline')
        if r['voltage_v']!=b['voltage_v']:
            raise ValueError('refinement changed vacuum voltage')
        changed=[k for k in BASE.__dict__ if r[k]!=b[k]]
        if r['study'] in STUDIES and changed!=[STUDIES[r['study']][0]]:
            raise ValueError(f'non-independent study: {changed}')
        scope=('combined_sensitivity_only' if r['study']=='high_combined' else
               'regularization_or_launch_model_sensitivity' if r['study'] in ('softening','launch_offset')
               else 'one_control_sensitivity')
        for solver in SOLVERS:
            for metric in METRICS:
                v,u=model_value(r,solver,metric),model_value(b,solver,metric)
                e=error(v,u)
                out.append(dict(gap_nm=key[0],nominal_first_ring_v_nm=key[1],law=key[2],
                                voltage_v=r['voltage_v'],study=r['study'],level=r['level'],
                                solver=solver,metric=metric,changed_controls=';'.join(changed),
                                base_value=u,repeat_value=v,signed_change=e,scope=scope,
                                base_status=b['status'],repeat_status=r['status'],
                                screen_status='not_evaluated' if e is None else
                                'observed_change_within_5pct' if abs(e)<=.05 else 'observed_change_above_5pct'))
    return out


def three_level_rows(data):
    """Report consecutive coarse/base/fine transitions, never a certified bound."""
    bases={(r['gap_nm'],r['nominal_first_ring_v_nm'],r['law']):r for r in data if r['study']=='base'}
    grouped=defaultdict(dict)
    for r in data:
        if r['study'] in STUDIES:
            grouped[(r['gap_nm'],r['nominal_first_ring_v_nm'],r['law'],r['study'])][r['level']]=r
    out=[]
    for (gap,f,law,study),levels in grouped.items():
        b=bases[(gap,f,law)]
        for solver in SOLVERS:
            for metric in SCORED:
                a,m,c=(model_value(r,solver,metric) for r in (levels.get('coarse'),b,levels.get('fine')))
                e1,e2=error(m,a),error(c,m)
                # Illustrative sensitivity screens matching the previous EV06D
                # field and current tolerances, extended to area and RMS.
                tol=.01 if metric=='first_ring_v_nm' else .05
                status=('incomplete_three_levels' if e1 is None or e2 is None else
                        'within_two_transitions_screen' if max(abs(e1),abs(e2))<=tol else
                        'above_at_least_one_transition')
                out.append(dict(gap_nm=gap,nominal_first_ring_v_nm=f,law=law,study=study,
                                voltage_v=b['voltage_v'],solver=solver,metric=metric,
                                coarse_value=a,base_value=m,fine_value=c,
                                coarse_to_base=e1,base_to_fine=e2,tolerance=tol,status=status,
                                scope='observed_transitions_not_error_bound'))
    return out


def derivative_rows(data):
    """Independent step sizes on fixed-V pairs; report both dI/dV and d ln I/d ln V."""
    by=defaultdict(dict)
    for r in data:
        if r['study'] not in ('base','bias_derivative') or r['nominal_first_ring_v_nm']!=8:
            continue
        key=(r['gap_nm'],r['nominal_first_ring_v_nm'],r['law'])
        offset=float(r['bias_log_offset'])
        if offset in by[key]:
            raise ValueError('duplicate bias offset')
        by[key][offset]=r
    out=[]
    for key,d in by.items():
        b=d.get(0.)
        if b is None:
            raise ValueError('missing derivative center')
        for r in d.values():
            if any(r[k]!=b[k] for k in BASE.__dict__) or not np.isclose(
                    r['voltage_v'],b['voltage_v']*np.exp(r['bias_log_offset']),rtol=1e-12):
                raise ValueError('bias derivative changed non-bias control')
        for solver in SOLVERS:
            values={}
            for h in (.01,.005):
                lo,hi=d.get(-h),d.get(h)
                a,c=model_value(lo,solver,'current_na'),model_value(hi,solver,'current_na')
                if a is not None and c is not None:
                    # A/V: nA -> A. Central secant at actual voltage points;
                    # log derivative uses the symmetric log-voltage steps.
                    values[h]=(1e-9*(c-a)/(hi['voltage_v']-lo['voltage_v']),
                               (np.log(c)-np.log(a))/(2*h))
            coarse=values.get(.01,(None,None));fine=values.get(.005,(None,None))
            out.append(dict(gap_nm=key[0],nominal_first_ring_v_nm=key[1],law=key[2],
                            voltage_v=b['voltage_v'],solver=solver,
                            conductance_coarse_a_v=coarse[0],conductance_fine_a_v=fine[0],
                            elasticity_coarse=coarse[1],elasticity_fine=fine[1],
                            conductance_step_change=error(fine[0],coarse[0]),
                            elasticity_step_change=error(fine[1],coarse[1]),
                            status='two_step_sensitivity' if .01 in values and .005 in values else
                                   'one_step_only' if values else 'not_evaluated'))
    return out


def derivative_comparisons(derivatives):
    out=[]
    by=defaultdict(dict)
    for r in derivatives:
        by[(r['gap_nm'],r['nominal_first_ring_v_nm'])][r['solver'],r['law']]=r
    for (gap,f),models in by.items():
        ref=models.get(('poisson','energy_resolved'),{})
        for k,r in models.items():
            for metric in ('conductance_fine_a_v','elasticity_fine'):
                e=error(r[metric],ref.get(metric))
                out.append(dict(gap_nm=gap,nominal_first_ring_v_nm=f,voltage_v=r['voltage_v'],
                                metric=metric,candidate='_'.join(k),reference='poisson_energy_resolved',
                                signed_error=e,comparison_status='sample_only' if e is not None else 'not_evaluated'))
    return out


def joint_rows(data,derivatives):
    """Separate approximation gates over all required fixed-bias observables.

    No approval: two-step derivatives and finite refinement screens do not
    bound the full error. A missing derivative stays missing, not zero.
    """
    slopes=defaultdict(dict)
    for r in derivatives:
        slopes[(r['gap_nm'],r['nominal_first_ring_v_nm'])][r['solver'],r['law']]=r
    out=[]
    for (gap,f,study),bylaw in select_groups(data):
        ref=('poisson','energy_resolved')
        models=[(s,l) for s in SOLVERS for l in LAWS if (s,l)!=ref]
        required=(*SCORED,'conductance_fine_a_v','elasticity_fine')
        for solver,law in models:
            candidate=solver,law
            errors={}
            for metric in required:
                if metric in SCORED:
                    v={(s,l):model_value(bylaw.get(l),s,metric) for s in SOLVERS for l in LAWS}
                else:
                    # Derivatives were calculated on BASE only, at nominal 8.
                    d=slopes.get((gap,f),{}) if study=='base' else {}
                    v={(s,l):positive(d.get((s,l),{}).get(metric)) for s in SOLVERS for l in LAWS}
                if solver=='laplace' and law!='energy_resolved':
                    a,b,c,d=(v[k] for k in (candidate,('poisson',law),('laplace','energy_resolved'),ref))
                    # Both paths and the combined result must satisfy the tolerance.
                    errors[metric]=[error(a,b),error(b,d),error(a,c),error(c,d),error(a,d)]
                else:
                    errors[metric]=[error(v[candidate],v[ref])]
            row=dict(gap_nm=gap,nominal_first_ring_v_nm=f,study=study,
                     voltage_v=next(iter(bylaw.values()))['voltage_v'],
                     candidate='_'.join(candidate),reference='_'.join(ref),
                     evaluated_metrics=';'.join(m for m,a in errors.items() if all(e is not None for e in a)),
                     missing_metrics=';'.join(m for m,a in errors.items() if any(e is None for e in a)),
                     automatic_selection='disabled_MV08B')
            for t in TOLS:
                failed=[m for m,a in errors.items() if any(e is not None and abs(e)>t for e in a)]
                row[f'screen_{int(t*100)}pct']=('reject_in_screen' if failed else
                     'incomplete' if row['missing_metrics'] else 'observed_pass_unqualified')
                row[f'failed_metrics_{int(t*100)}pct']=';'.join(failed)
            out.append(row)
    return out


def archive_checks(data):
    old=read(ROOT/'experiments/mv06/tip-pairs.csv')+read(ROOT/'experiments/mv07cd/new-tip-runs.csv')
    by={(int(r['gap_nm']),float(r['nominal_first_ring_v_nm']),r['law']):r
        for r in old if r['mesh']=='32' and r['status']=='ok'}
    out=[]
    for r in data:
        if r['study']!='base' or r['law'] not in ('fn','planar_mg'):
            continue
        a=by.get((r['gap_nm'],r['nominal_first_ring_v_nm'],r['law']))
        if a is None:
            continue
        for k in ('mesh','groups','segments','launch_nm','soft_nm','rtol','max_step','tolerance','voltage_v'):
            if not np.isclose(r[k],float(a[k]),rtol=1e-10,atol=0.):
                raise ValueError('historical comparison did not match '+k)
        for solver in SOLVERS:
            out.append(dict(gap_nm=r['gap_nm'],nominal_first_ring_v_nm=r['nominal_first_ring_v_nm'],
                            law=r['law'],solver=solver,voltage_v=r['voltage_v'],
                            archive_current_na=float(a[solver+'_na']),new_current_na=model_value(r,solver,'current_na'),
                            signed_error=error(model_value(r,solver,'current_na'),a[solver+'_na'])))
    return out


def plot(out,predictions,sensitivity,derivatives,transitions=()):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colors=['#4477aa','#ee7733','#228833','#aa3377']
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for axis,metric in zip(ax.flat,('current_na','first_ring_v_nm','area_nm2','spot_rms_nm')):
        selected=[r for r in predictions if r['metric']==metric and r['study']=='base']
        if not selected:
            continue
        labels=[f"{r['gap_nm']} nm / {r['nominal_first_ring_v_nm']:g} V/nm" for r in selected]
        x=np.arange(len(selected))
        for i,(l,c) in enumerate(zip(LAWS,colors)):
            po=[r.get('poisson_'+l) or np.nan for r in selected]
            la=[r.get('laplace_'+l) or np.nan for r in selected]
            if any(np.isfinite(po)):
                axis.plot(x,po,marker='o',color=c,label=l.replace('_',' '))
            if any(np.isfinite(la)):
                axis.plot(x,la,marker='x',ls=':',color=c)
        axis.set_xticks(x,labels,rotation=20,ha='right')
        axis.set_title(metric.replace('_',' '));axis.grid(alpha=.22)
        if metric=='current_na':axis.set_yscale('log')
    if ax[0,0].get_legend_handles_labels()[0]:ax[0,0].legend(fontsize=8)
    fig.suptitle('Fixed-vacuum tip comparison · solid Poisson / dotted Laplace')
    fig.savefig(out/'hierarchy.png',dpi=150);plt.close(fig)

    if not any(r['gap_nm']==5 and r['signed_change'] is not None for r in sensitivity):
        (out/'sensitivity.png').unlink(missing_ok=True)
    if any(r['gap_nm']==5 and r['signed_change'] is not None for r in sensitivity):
        fig,ax=plt.subplots(1,2,figsize=(12,5.5),layout='constrained')
        for axis,law in zip(ax,('curved_mg','energy_resolved')):
            sel=[r for r in sensitivity if r['law']==law and r['solver']=='poisson' and
                 r['gap_nm']==5 and r['metric'] in SCORED and r['level']=='fine']
            labels=list(dict.fromkeys(r['study'] for r in sel))
            for metric,c in zip(SCORED,['#4477aa','#66ccee','#228833','#ee7733','#aa3377']):
                vals={r['study']:100*r['signed_change'] for r in sel if r['metric']==metric and r['signed_change'] is not None}
                axis.plot([vals.get(k,np.nan) for k in labels],range(len(labels)),'.-',label=metric.replace('_',' '),color=c)
            axis.axvspan(-5,5,color='#228833',alpha=.1);axis.axvline(0,color='.5',lw=.8)
            axis.set_yticks(range(len(labels)),labels=[x.replace('_',' ') for x in labels])
            axis.set(xlabel='Change vs baseline (%)',title=law.replace('_',' '));axis.grid(alpha=.2)
        ax[1].legend(fontsize=7,loc='best');fig.suptitle('One-control sensitivity at 5 nm / nominal 8 V/nm')
        fig.savefig(out/'sensitivity.png',dpi=150);plt.close(fig)
    # Distinguish the two consecutive transitions, instead of declaring
    # convergence from only the last favorable grid change.
    three=[r for r in transitions if r['solver']=='poisson' and
           r['study'] in ('mesh','launch_groups') and
           r['coarse_to_base'] is not None and r['base_to_fine'] is not None]
    if three:
        fig,ax=plt.subplots(1,2,figsize=(11,5.7),sharey=True,layout='constrained')
        for axis,metric in zip(ax,('current_na','spot_rms_nm')):
            sel=[r for r in three if r['metric']==metric]
            labels=[f"{r['gap_nm']} nm / {r['law'].replace('energy_resolved','ER').replace('curved_mg','curved MG')} / {r['study'].replace('_',' ')}" for r in sel]
            y=np.arange(len(sel))
            axis.barh(y-.18,[100*r['coarse_to_base'] for r in sel],height=.32,label='Coarse → base',color='#4477aa')
            axis.barh(y+.18,[100*r['base_to_fine'] for r in sel],height=.32,label='Base → fine',color='#ee7733')
            axis.axvspan(-5,5,color='#228833',alpha=.09)
            axis.axvline(0,color='.4',lw=.8)
            axis.set(yticks=y,yticklabels=labels,xlabel='Signed change (%)',
                     title='Emitted current' if metric=='current_na' else 'Cap spot RMS')
            axis.grid(axis='x',alpha=.2)
        ax[0].invert_yaxis();ax[1].tick_params(labelleft=False)
        handles,labels=ax[0].get_legend_handles_labels()
        fig.legend(handles,labels,loc='outside lower center',ncols=2,fontsize=9)
        fig.suptitle('Independent three-level Poisson sensitivity · nominal 8 V/nm')
        fig.savefig(out/'three-level.png',dpi=150);plt.close(fig)
    if derivatives:
        fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
        for axis,metric in zip(ax,('conductance_fine_a_v','elasticity_fine')):
            for law,c in zip(LAWS,colors):
                for solver,ls in [('poisson','-'),('laplace',':')]:
                    r=[d for d in derivatives if d['law']==law and d['solver']==solver and d[metric] is not None]
                    if r:axis.plot([d['gap_nm'] for d in r],[d[metric] for d in r],
                                   'o',ls=ls,color=c,label=law+' '+solver if metric=='elasticity_fine' else None)
            axis.set(title=metric.replace('_',' '),xlabel='Gap (nm)',xscale='log')
            if metric=='conductance_fine_a_v':axis.set_yscale('log')
            axis.grid(alpha=.2)
        ax[1].legend(fontsize=7,ncol=2);fig.suptitle('Fixed-voltage differential response · nominal 8 V/nm')
        fig.savefig(out/'derivatives.png',dpi=150);plt.close(fig)


def export(jobs,rows,out):
    data=joined(jobs,rows)
    predictions,comparisons,gates=comparison_rows(data)
    sensitivity=sensitivity_rows(data)
    derivatives=derivative_rows(data) if any(r['study']=='bias_derivative' for r in data) else []
    checks=archive_checks(data)
    for name,r in [('runs',data),('predictions',predictions),('comparisons',comparisons),('path-gates',gates),
                   ('sensitivity',sensitivity),('three-level',three_level_rows(data)),('derivatives',derivatives),
                   ('joint-screen',joint_rows(data,derivatives)),
                   ('derivative-comparisons',derivative_comparisons(derivatives)),('historical-checks',checks)]:
        write(out/(name+'.csv'),r)
    summary=dict(expected_runs=len(jobs),status_counts=dict(Counter(r['status'] for r in data)),
                 baseline_law_runs=sum(r['study']=='base' and r['status']=='ok' for r in data),
                 sensitivity_studies_requested=sum(r['study'] in STUDIES for r in data),
                 sensitivity_studies_resolved=sum(r['study'] in STUDIES and r['status']=='ok' for r in data),
                 two_step_derivatives=sum(r['status']=='two_step_sensitivity' for r in derivatives),
                 all_shortcuts_unqualified=True)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    plot(out,predictions,sensitivity,derivatives,three_level_rows(data))
    print(json.dumps(summary,indent=2),flush=True)
