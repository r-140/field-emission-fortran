"""Audit a frozen endpoint policy on overlapping and independent voltage stencils."""
import json
import math

from mv08b import read
from mv08b_report import write
from mv08b5_report import require
from mv09b import REFERENCE
from mv09d_design import LAWS_TESTED
from mv09e_policy import ORDER, REF, METRICS, Limits, screen
from mv09e_report import audit_grid, values_for, label
from mv09f_policy import choose
from mv09f_report import G_LIMITS
from mv09f_sweep import support
from mv09g_report import stats
from mv09h_sweep import (CASES, CENTERS, ENDS, H, INTERLEAVED, LEVELS, PLANS,
                         TIGHT, TIGHT_CASES, TIGHT_CENTERS, TIGHT_GRID)

PRIMARY='ends'


def evidence(raw,name,plan):
    grid=support(PLANS[plan])
    return [r for r in raw if r['study']==name and float(r['step']) in grid]


def prepare(name,plan,block):
    centers=PLANS[plan]
    grid=support(centers)
    if len(block)!=len(LEVELS)*len(LAWS_TESTED)*len(grid):
        raise ValueError('incorrect support for '+plan)
    rows=audit_grid(name,block,grid,cases=CASES)
    vals=values_for(rows,H,grid,centers)
    checks={(key,j):screen(vals,key,j) for key in ORDER for j in centers}
    # Reconstruct a single setup per resolution for every strategy.
    # Average the observed setups across batches to avoid charging for chunking.
    setup=sum(sum(float(rows[l,REFERENCE,j]['setup_s']) for j in grid)/len(grid)
              for l in LEVELS)
    seconds=setup+sum(float(r['pair_s']) for r in rows.values())
    return checks,vals,seconds


def decide(plan,checks,limits):
    return choose(plan,checks,limits,plans=PLANS)


def pilot_choices(raw):
    if len(raw)!=len(CASES)*len(support(ENDS))*len(LEVELS)*len(LAWS_TESTED):
        raise ValueError('unexpected pilot size')
    result=[]
    for name,(_,_,tol) in CASES.items():
        checks,_,seconds=prepare(name,PRIMARY,evidence(raw,name,PRIMARY))
        result.append(dict(study=name,selected=label(decide(PRIMARY,checks,Limits(tol))),
                           qualification_s=seconds))
    return result


def controls_for(name,raw):
    levels={'tight':TIGHT}
    keys=(REF,(REFERENCE,'laplace'))
    rows=audit_grid(name,raw,TIGHT_GRID,cases=TIGHT_CASES,levels=levels,laws=(REFERENCE,))
    values=values_for(rows,H/2,TIGHT_GRID,TIGHT_CENTERS,levels=levels,branches=keys)
    return {(key,j):values['tight',key,2*j] for key in keys for j in CENTERS}


def peaks(x,ends=ENDS):
    """Report discrete peaks only. Flat endpoints and ties do not count as excess."""
    if set(x)!=set(CENTERS) or any(not math.isfinite(y) or y<0 for y in x.values()):
        raise ValueError('bad peak data')
    edge=max(x[j] for j in ends)
    peak=max(x,key=x.get)
    interior=max((j for j in CENTERS if j not in ends),key=x.get)
    extra=max(0.,x[interior]-edge)
    return dict(endpoint_max=edge,interior_max=x[interior],interior_step=interior,
                maximum=x[peak],peak_step=peak,excess=extra,
                independent_excess=max(0.,max(x[j] for j in INTERLEAVED)-edge))


def diagnostics(name,checks,values,tight):
    data=[]
    for key in ORDER:
        for j in CENTERS:
            ref=tight[REF,j]
            v=values['standard',key,j]
            require(v['voltage_v'],ref['voltage_v'])
            r=dict(study=name,step=j,voltage_v=ref['voltage_v'],branch=label(key),
                   endpoint=j in ENDS,independent=j in INTERLEAVED,
                   suppression=1-ref['i']/tight[(REFERENCE,'laplace'),j]['i'])
            for k in METRICS:
                r['score_'+k]=checks[key,j][k]
                r['reference_'+k]=ref[k]
                r['standard_'+k]=v[k]
                r['error_'+k]=v[k]/ref[k]-1
                r['fine_error_'+k]=values['fine',key,j][k]/ref[k]-1
            data.append(r)
    return data


def extrema(data):
    for key in ORDER:
        block=[r for r in data if r['branch']==label(key)]
        for kind in ('score','error','fine_error'):
            for k in METRICS:
                x={r['step']:abs(r[kind+'_'+k]) for r in block}
                peak=peaks(x)
                where=peak['peak_step']
                row=next(r for r in block if r['step']==where)
                # Compare the same physical discrepancy after mesh refinement.
                # This is a sensitivity diagnostic, not an uncertainty bound.
                persists=None
                if kind!='score':
                    other='error' if kind=='fine_error' else 'fine_error'
                    y={r['step']:abs(r[other+'_'+k]) for r in block}
                    persists=peak['excess']>0 and y[where]>max(y[j] for j in ENDS)
                yield dict(study=block[0]['study'],branch=label(key),kind=kind,metric=k,
                           peak_voltage_v=row['voltage_v'],also_above_on_other_mesh=persists,**peak)


def assess(name,plan,prepared,data,limits):
    checks,_,seconds=prepared[plan]
    full=prepared['dense'][0]
    key=decide(plan,checks,limits)
    dense=decide('dense',full,limits)
    result=dict(study=name,plan=plan,i_limit=limits.i,g_limit=limits.g,rms_limit=limits.rms,
                selected=label(key),dense=label(dense),qualification_s=seconds,
                reference_solves=len(LEVELS)*len(support(PLANS[plan])))
    if key is None:
        return dict(result,status='unresolved',miss=None,tight_failure=None,independent_miss=None,
                    independent_tight_failure=None)
    block=[r for r in data if r['branch']==label(key)]
    missed=[]
    failures=[]
    for k in METRICS:
        threshold=getattr(limits,k)
        errors={r['step']:abs(r['error_'+k]) for r in block}
        for j in CENTERS:
            if j not in PLANS[plan] and max(full[key,j][k],full[REF,j][k])>threshold:
                missed.append((k,j))
            if errors[j]>threshold:
                failures.append((k,j))
        result['max_'+k]=max(errors.values())
        result['peak_'+k]=max(errors,key=errors.get)
        result['excess_'+k]=result['max_'+k]-max(errors[j] for j in PLANS[plan])
    return dict(result,status='failed' if missed or failures else 'passed',
                miss=bool(missed),tight_failure=bool(failures),
                independent_miss=any(j in INTERLEAVED for k,j in missed),
                independent_tight_failure=any(j in INTERLEAVED for k,j in failures),
                omitted=' '.join(f'{k}@{j:g}' for k,j in missed),
                violations=' '.join(f'{k}@{j:g}' for k,j in failures))


def mismatch_bands(name,plan,prepared,tol):
    """Partition G budgets at actual screening thresholds, without interpolating in V."""
    trial=prepared[plan][0]
    full=prepared['dense'][0]
    low,high=G_LIMITS[0],G_LIMITS[-1]
    cuts={low,high}
    for checks in (trial,full):
        for key in ORDER:
            threshold=max(row['g'] for (branch,j),row in checks.items() if branch==key)
            if low<threshold<high:
                cuts.add(threshold)
    cuts=sorted(cuts)
    for a,b in zip(cuts,cuts[1:]):
        limits=Limits(tol,a)
        key=decide(plan,trial,limits)
        dense=decide('dense',full,limits)
        if key!=dense:
            yield dict(study=name,plan=plan,g_min_inclusive=a,g_max_exclusive=b,
                       width_pp=100*(b-a),selected=label(key),dense=label(dense))


def analyze(raw,controls):
    if (len(raw)!=len(CASES)*len(support(CENTERS))*len(LEVELS)*len(LAWS_TESTED)
            or len(controls)!=len(CASES)*len(TIGHT_GRID)):
        raise ValueError('incomplete transfer campaign')
    if not set(support(ENDS)).isdisjoint(support(INTERLEAVED)):
        raise ValueError('overlap between independent and endpoint data')
    main,stress,diagnostic,peaks_table,bands=[],[],[],[],[]
    for name,(_,_,tol) in CASES.items():
        prepared={plan:prepare(name,plan,evidence(raw,name,plan)) for plan in PLANS}
        full,values,_=prepared['dense']
        tight=controls_for(name,controls)
        data=diagnostics(name,full,values,tight)
        diagnostic.extend(data)
        peaks_table.extend(extrema(data))
        for plan in PLANS:
            main.append(assess(name,plan,prepared,data,Limits(tol)))
            bands.extend(mismatch_bands(name,plan,prepared,tol))
            for g in G_LIMITS:
                r=assess(name,plan,prepared,data,Limits(tol,g))
                stress.append({k:r.get(k) for k in ('study','plan','g_limit','selected','dense',
                               'status','miss','independent_miss','tight_failure',
                               'independent_tight_failure','omitted','violations')})
    return main,stress,diagnostic,peaks_table,bands


def summarize(main,stress,bands):
    totals={}
    for plan in PLANS:
        rows=[r for r in main if r['plan']==plan]
        sensitivity=[r for r in stress if r['plan']==plan]
        totals[plan]=dict(defaults=stats(rows),sensitivity=stats(sensitivity),
                          reference_solves=rows[0]['reference_solves'],
                          estimated_seconds=sum(r['qualification_s'] for r in rows),
                          independent_misses=sum(bool(r['independent_miss']) for r in sensitivity),
                          independent_failures=sum(bool(r['independent_tight_failure']) for r in sensitivity),
                          mismatch_pp_by_case={n:sum(r['width_pp'] for r in bands
                              if r['study']==n and r['plan']==plan) for n in CASES})
    return totals


def report(base,out):
    main,stress,diag,peaks_table,bands=analyze(read(base/'stencils.csv'),read(base/'controls.csv'))
    totals=summarize(main,stress,bands)
    out.mkdir(parents=True,exist_ok=True)
    for name,rows in [('intervals',main),('sensitivity',stress),('diagnostics',diag),
                      ('extrema',peaks_table),('mismatch_bands',bands)]:
        write(out/(name+'.csv'),rows)
    (out/'summary.json').write_text(json.dumps(totals,indent=2,allow_nan=False)+'\n')
    print(totals[PRIMARY])
    plot(out/'endpoints.png',diag,main)
    return totals


def plot(path,diag,main,ru=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(left,right)=plt.subplots(1,2,figsize=(11.8,5.25))
    names={'laplace':'Лаплас' if ru else 'Laplace','poisson':'Пуассон' if ru else 'Poisson'}
    colors=['#9d3621','#b27000','#006d55','#225ca0']
    for name,color in zip(CASES,colors):
        selected=next(r['selected'] for r in main if r['plan']==PRIMARY and r['study']==name)
        short=label((REFERENCE,'laplace'))
        if selected=='none':
            continue
        law,solver=selected.split('/')
        legend=name+'   ·   '+('ER' if law==REFERENCE else 'MG')+' + '+names[solver]
        for ax,branch,field in [(left,short,'score_g'),(right,selected,'error_g')]:
            block=[r for r in diag if r['study']==name and r['branch']==branch]
            x=[100*math.expm1(r['step']*H) for r in block]
            y=[100*r[field] for r in block]
            ax.plot(x,y,color=color,lw=1.8,label=legend)
            for i,r in enumerate(block):
                marker='D' if r['independent'] else 'o'
                ax.plot(x[i],y[i],marker=marker,color=color,ms=6 if r['endpoint'] else 4,
                        mfc='white' if r['independent'] else color)
    left.axhline(5,color='#445461',lw=.9,ls='--')
    left.set_title('ER + Лаплас для всех серий' if ru else 'ER + Laplace in every series',fontsize=12)
    left.set_ylabel('Оценка ошибки dI/dV с запасом, %' if ru else 'Conductance screen incl. reserves (%)')
    right.set_title('Выбор по двум границам' if ru else 'Pair chosen by the endpoints',fontsize=12)
    right.axhline(0,color='#445461',lw=.8)
    right.set_ylabel('Отклонение dI/dV от эталона, %' if ru else 'Signed error vs third grid (%)')
    for ax in (left,right):
        ax.set_xlabel('Отклонение напряжения от центрального, %' if ru else 'Voltage relative to center (% change)')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(alpha=.15)
    fig.legend(*right.get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False,fontsize=9)
    fig.suptitle('MV-09H   /   Проверка внутри интервала напряжений' if ru else
                 'MV-09H   /   Testing the interval interior',fontsize=15)
    fig.text(.5,.103,'Ромбы обозначают независимые точки. В легенде указана пара моделей для правого графика.' if ru
             else 'Diamonds mark disjoint stencils. The legend gives the pairs used in the right panel.',
             ha='center',fontsize=10)
    fig.tight_layout(rect=(0,.14,1,.97))
    fig.savefig(path,dpi=165)
    plt.close(fig)
