"""Withheld voltage checks, cost reconstruction and break-even analysis."""
import json

from mv08b import read
from mv08b_report import write, positive, SOLVERS
from mv08b2_report import select
from mv08b5_report import require
from mv09b import REFERENCE
from mv09b_report import match
from mv09d_design import LAWS_TESTED
from mv09e_policy import REF, ORDER, METRICS, Limits
from mv09e_report import label
from mv09e_sweep import ARCHIVE as PRIOR, GRID, point
from mv09f_policy import choose, prepare, qualify, recover
from mv09f_sweep import CASES, LEVELS, DENSE, MIDPOINTS, PLANS, support

# The stress sweep varies only the conductance tolerance in 0.25 pp steps.
G_LIMITS=tuple(i/400 for i in range(4,61))


def validate_size(raw,centers):
    if len(raw)!=len(CASES)*len(LEVELS)*len(LAWS_TESTED)*len(support(centers)):
        raise ValueError('incomplete campaign')


def evidence(raw,name,plan):
    grid=support(PLANS[plan])
    return [r for r in raw if r['study']==name and float(r['step']) in grid]


def assess(plan,key,checks,values,limits):
    """Report rule violations separately from measured branch discrepancies."""
    if key is None:
        return dict(status='unresolved',miss=None,raw_miss=None,midpoint_miss=None)
    unseen=[j for j in DENSE if j not in PLANS[plan]]
    failed=[]
    raw_failed=[]
    summary={}
    for k in METRICS:
        threshold=getattr(limits,k)
        errors={j:max(abs(values[l,key,j][k]/values[l,REF,j][k]-1) for l in LEVELS)
                for j in DENSE}
        summary['max_'+k]=max(errors.values())
        summary['max_screen_'+k]=max(checks[key,j][k] for j in DENSE)
        for j in unseen:
            if max(checks[key,j][k],checks[REF,j][k])>threshold:
                failed.append((j,k))
            if errors[j]>threshold:
                raw_failed.append((j,k))
    return dict(status='failed' if failed else 'passed',miss=bool(failed),raw_miss=bool(raw_failed),
                midpoint_miss=any(j in MIDPOINTS for j,k in failed),
                violations=' '.join(f'{k}@{j:g}' for j,k in failed),**summary)


def timings(name,bench,base):
    times={}
    for solver in SOLVERS:
        elapsed=0.
        for j in GRID:
            r=select(bench,study=name,step=j,solver=solver)
            b=select(base,study=name,level='standard',step=j,law=REFERENCE)
            order=(j+list(CASES).index(name)+int(solver=='poisson'))%2
            match(r,status='ok',scope='forced',requested_law=REFERENCE,law=REFERENCE,
                  requested_solver=solver,voltage_v=float(b['voltage_v']),order=order,
                  **vars(point(name,j)))
            require(r['current_na'],b[solver+'_current_na'],3e-4)
            if not positive(r['elapsed_s']):
                raise ValueError('invalid time')
            elapsed+=float(r['elapsed_s'])
        times[REFERENCE,solver]=elapsed
    return times


def analyze(base,mid,bench,live):
    validate_size(base,PLANS['mv09e'])
    validate_size(mid,MIDPOINTS)
    validate_size(live,PLANS['high'])
    if len(bench)!=len(CASES)*len(GRID)*len(SOLVERS):
        raise ValueError('incomplete timing data')
    comparisons,stress,diagnostics=[],[],[]
    for name,(_,_,tol) in CASES.items():
        times=timings(name,bench,base)
        limits=Limits(tol)
        # Reconstruct each sparse decision with only its physical support.
        pilots={}
        for plan in PLANS:
            if plan!='dense':
                pilots[plan]=qualify(name,plan,evidence(base,name,plan))
        repeat=evidence(live,name,'high')
        measured,live_checks=qualify(name,'high',repeat)
        old,old_checks=pilots['high']
        if measured['selected']!=old['selected']:
            raise ValueError('sparse replay changed choice')
        for pair in old_checks:
            for k in METRICS:
                require(live_checks[pair][k],old_checks[pair][k],1e-6)
        full=evidence(base+mid,name,'dense')
        dense,values,_=prepare(name,'dense',full)
        pilots['dense']=qualify(name,'dense',full)
        for key in ORDER:
            for j in DENSE:
                diagnostics.append(dict(study=name,step=j,branch=label(key),
                    midpoint=j in MIDPOINTS,voltage_v=values['standard',key,j]['voltage_v'],
                    **dense[key,j]))
        for plan,(record,subset) in pilots.items():
            selected=choose(plan,subset,limits)
            metrics=assess(plan,selected,dense,values,limits)
            reference=times[REF]
            cost=measured['qualification_s'] if plan=='high' else record['qualification_s']
            replay=times.get(selected)
            payoff=None
            if metrics['status']=='passed' and selected!=REF and replay is not None:
                payoff=recover(cost,reference,replay)
            comparisons.append(dict(**record,**metrics,reference_s=reference,replay_s=replay,
                                    live_qualification_s=cost if plan=='high' else None,
                                    break_even=payoff))
            for g in G_LIMITS:
                custom=Limits(tol,g)
                key=choose(plan,subset,custom)
                result=assess(plan,key,dense,values,custom)
                stress.append(dict(study=name,plan=plan,g_limit=g,selected=label(key),
                                   **{k:result.get(k) for k in ('status','miss','raw_miss',
                                      'midpoint_miss','violations','max_g','max_screen_g')}))
    return comparisons,stress,diagnostics


def aggregate(records,stress):
    result=[]
    for plan in PLANS:
        rows=[r for r in records if r['plan']==plan]
        trials=[r for r in stress if r['plan']==plan]
        def counts(data):
            return dict(shortcuts=sum(d['selected'] not in (label(REF),'none') for d in data),
                        missed=sum(bool(d['miss']) for d in data),
                        direct_misses=sum(bool(d['raw_miss']) for d in data),
                        midpoint_misses=sum(bool(d['midpoint_miss']) for d in data),
                        unresolved=sum(d['status']=='unresolved' for d in data))
        result.append(dict(plan=plan,voltages=rows[0]['voltages'],references=rows[0]['references'],
                           seconds=sum(d['qualification_s'] for d in rows),
                           defaults=counts(rows),stress=counts(trials)))
    prior=next(x for x in result if x['plan']=='mv09e')
    for item in result:
        item['time_ratio_to_mv09e']=item['seconds']/prior['seconds']
    return result


def report(base,out):
    records,stress,diagnostics=analyze(read(PRIOR/'stencils.csv'),read(base/'midpoints.csv'),
                                      read(base/'benchmark.csv'),read(base/'high/runs.csv'))
    totals=aggregate(records,stress)
    out.mkdir(parents=True,exist_ok=True)
    for name,rows in [('comparison',records),('dense',diagnostics),('stress',stress)]:
        write(out/(name+'.csv'),rows)
    (out/'summary.json').write_text(json.dumps(totals,indent=2,allow_nan=False)+'\n')
    for s in totals:
        print(s['plan'],s['references'],'references per interval, misses',
              s['defaults']['missed'],'default,',s['stress']['missed'],'stress')
    plot(out/'sampling.png',diagnostics,totals)
    return totals


def plot(path,diagnostics,totals,ru=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(left,right)=plt.subplots(1,2,figsize=(11.8,4.9),gridspec_kw={'width_ratios':[1.2,1]})
    cu=[r for r in diagnostics if r['study']=='Cu' and r['branch']==label((REFERENCE,'laplace'))]
    left.plot([r['voltage_v'] for r in cu],[100*r['g'] for r in cu],color='#2a6a87',lw=2)
    for mid,marker,c,caption in [(False,'o','#125570','MV-09E'),
                                (True,'D','#b24b20','Новые точки' if ru else 'Withheld')]:
        data=[r for r in cu if r['midpoint']==mid]
        left.scatter([r['voltage_v'] for r in data],[100*r['g'] for r in data],
                     s=48,marker=marker,color=c,edgecolor='white',label=caption,zorder=3)
    left.axhline(5,color='#ac3622',ls='--',lw=1.3,label='Допуск 5%' if ru else '5% limit')
    left.set_title('Cu   /   ER + Лаплас' if ru else 'Cu   /   ER + Laplace')
    left.set_xlabel('Напряжение, В' if ru else 'Voltage (V)')
    left.set_ylabel('Оценка ошибки dI/dV с запасом, %' if ru else 'Conductance screen incl. reserves (%)')
    left.legend(frameon=False,fontsize=9)
    rows=[r for r in totals if r['plan'] in ('center','high','center_high','ends','mv09e','dense')]
    captions=(['Середина','Верхний край','Середина и верх','Оба края','MV-09E','Плотная сетка']
              if ru else ['Center','High end','Center + high','Both ends','MV-09E','Dense'])
    bars=right.barh(captions,[r['references'] for r in rows],
                    color=['#b24b20' if r['defaults']['missed'] else '#266885' for r in rows])
    right.bar_label(bars,padding=4)
    right.invert_yaxis()
    right.set_xlim(0,39)
    right.set_xlabel('Расчёты ER + Пуассон на двух сетках' if ru else 'ER + Poisson solves on both meshes')
    right.set_title('Стоимость проверки интервала' if ru else 'Cost per interval')
    left.grid(alpha=.15)
    right.grid(axis='x',alpha=.15)
    for ax in [left,right]:
        ax.spines[['top','right']].set_visible(False)
    fig.suptitle('MV-09F   /   Выбор напряжений для проверки модели' if ru else
                 'MV-09F   /   Choosing voltages for interval qualification',fontsize=15)
    fig.text(.5,.015,'Оранжевая полоса отмечает пропуск при стандартных допусках.' if ru else
             'An orange bar marks a missed screen at the default tolerances.',ha='center',fontsize=10)
    fig.tight_layout(rect=(0,.06,1,.97))
    fig.savefig(path,dpi=165)
    plt.close(fig)
