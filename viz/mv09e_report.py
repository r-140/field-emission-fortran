"""Reconstruct the physical observables and compare two selection policies."""
from collections import Counter
import json
import math

from mv08b import read
from mv08b_report import write, positive, SOLVERS
from mv08b2_report import select
from mv08b5_report import require
from mv08b6 import ASPECT, voltage
from mv09a import residual_limits
from mv09b_report import match
from mv09c_report import derivative
from mv09d_design import PHI, LAWS_TESTED
from mv09d_report import audit_branch, bounds
from mv09e_sweep import CASES, GRID, CENTERS, PILOT, LEVELS, point
from mv09e_policy import REF, ORDER, METRICS, Limits, screen, decide


def label(key):
    return '/'.join(key) if key else 'none'


def audit_grid(name,raw,grid,*,cases=CASES,levels=LEVELS,laws=LAWS_TESTED):
    p,h,_=cases[name]
    v0=voltage(p.radius_nm,p.gap_nm,p.field_v_nm)
    block=[r for r in raw if r['study']==name]
    if len(block)!=len(grid)*len(levels)*len(laws):
        raise ValueError('incomplete sweep '+name)
    rows={}
    for level,c in levels.items():
        for law in laws:
            for j in grid:
                r=select(block,level=level,law=law,step=j)
                v=v0*math.exp(j*h)
                match(r,**vars(c),status='ok',laplace_status='ok',poisson_status='ok',
                      voltage_v=v,vacuum_v=v,gap_nm=p.gap_nm,radius_nm=p.radius_nm,
                      method='gauss',bias_condition='fixed_vacuum',metal=p.metal,
                      height_nm=ASPECT*p.radius_nm,phi_ev=PHI[p.metal],bias_log_offset=j*h,
                      nominal_first_ring_v_nm=p.field_v_nm*math.exp(j*h))
                limits=residual_limits(v)
                limits.update(charge_residual=c.tolerance,flight_residual=c.tolerance,
                              current_residual=c.tolerance,max_moment_residual=1e-10,
                              laplace_energy_error_v=5e-5*v,laplace_boundary_residual_v=1e-8,
                              laplace_uncovered_fraction=.005,poisson_uncovered_fraction=.005)
                bounds(r,limits)
                require(r['poisson_na'],r['poisson_current_na'])
                if not 0<float(r['closure_s'])<float(r['pair_s'])<math.inf or not positive(r['setup_s']):
                    raise ValueError('invalid timing')
                for s in SOLVERS:
                    if not positive(r[s+'_current_na']) or not positive(r[s+'_spot_rms_nm']):
                        raise ValueError('invalid observable')
                rows[level,law,j]=r
    return rows


def audit(name,raw,auto):
    tol=CASES[name][2]
    rows=audit_grid(name,raw,GRID)
    decisions={}
    for j in GRID:
        r=select(auto,study=name,step=j)
        match(r,tolerance=tol)
        audit_branch(r,point(name,j),'trial',tol,0)
        fixed=rows['standard',r['law'],j]
        require(r['current_na'],fixed[r['solver']+'_current_na'],3e-4)
        decisions[j]=(r['law'],r['solver'])
    return rows,decisions


def values_for(rows,h,grid=GRID,centers=CENTERS,*,levels=LEVELS,branches=ORDER):
    values={}
    for level in levels:
        for key in branches:
            law,s=key
            currents={j:float(rows[level,law,j][s+'_current_na']) for j in grid}
            for j in centers:
                r=rows[level,law,j]
                v=float(r['voltage_v'])
                slope,change=derivative({t:currents[j+t] for t in (-2,-1,1,2)},v,h)
                values[level,key,j]=dict(i=currents[j],g=slope,rms=float(r[s+'_spot_rms_nm']),
                                         voltage_v=v,step_change=change)
    return values


def compare(name,rows,choices,values,selected):
    # Use the same centered difference for both policies on the same
    # tightened current data. Do not extrapolate across branch changes.
    h=CASES[name][1]
    def current(j,key):
        return float(rows['standard',key[0],j][key[1]+'_current_na'])
    for j in CENTERS:
        ref=values['standard',REF,j]
        v=ref['voltage_v']
        for policy,key in [('pointwise',choices[j]),('interval',selected)]:
            if key is None:
                continue
            left,right=(choices[j-1],choices[j+1]) if policy=='pointwise' else (key,key)
            g=(current(j+1,right)-current(j-1,left))/(2*h*v)
            value=values['standard',key,j]
            yield dict(study=name,policy=policy,step=j,voltage_v=v,branch=label(key),
                       switch=len({left,key,right})>1,current_na=value['i'],g_na_v=g,
                       rms_nm=value['rms'],reference_na=ref['i'],reference_g_na_v=ref['g'],
                       reference_rms_nm=ref['rms'],i_error=value['i']/ref['i']-1,
                       g_error=g/ref['g']-1,rms_error=value['rms']/ref['rms']-1)


def evaluate(raw,auto,limits=None):
    if len(auto)!=len(CASES)*len(GRID) or len(raw)!=len(CASES)*len(GRID)*len(LEVELS)*len(LAWS_TESTED):
        raise ValueError('campaign size mismatch')
    scores,results,summary=[],[],[]
    for name,(_,h,tol) in CASES.items():
        rows,choices=audit(name,raw,auto)
        values=values_for(rows,h)
        checks={(key,j):screen(values,key,j) for key in ORDER for j in CENTERS}
        budget=limits[name] if isinstance(limits,dict) else limits or Limits(tol)
        proposal,selected,reason=decide(checks,budget)
        for (key,j),test in checks.items():
            scores.append(dict(study=name,step=j,pilot=j in PILOT,branch=label(key),**test))
        curves=list(compare(name,rows,choices,values,selected))
        results.extend(curves)
        record=dict(study=name,i_limit=budget.i,g_limit=budget.g,rms_limit=budget.rms,
                    pointwise_i_limit=tol,proposal=label(proposal),selected=label(selected),reason=reason)
        for policy in ('pointwise','interval'):
            subset=[r for r in curves if r['policy']==policy]
            if not subset:
                continue
            record[policy+'_negative']=sum(r['g_na_v']<0 for r in subset)
            for k in METRICS:
                record[policy+'_max_'+k]=max(abs(r[k+'_error']) for r in subset)
        record['auto_s']=sum(float(r['elapsed_s']) for r in auto if r['study']==name)
        record['qualification_s']=sum(float(r['pair_s']) for r in rows.values())+sum(
            float(rows[level,LAWS_TESTED[0],0]['setup_s']) for level in LEVELS)
        summary.append(record)
    return scores,results,summary


def timing(raw,replay,summary):
    expected=0
    for s in summary:
        if s['selected']=='none':
            continue
        name=s['study']
        law,solver=s['selected'].split('/')
        elapsed=0.
        for j in GRID:
            r=select(replay,study=name,step=j)
            forced=select(raw,study=name,level='standard',step=j,law=law)
            match(r,status='ok',scope='forced',requested_law=law,requested_solver=solver,
                  law=law,solver=solver,voltage_v=float(forced['voltage_v']),**vars(point(name,j)))
            require(r['current_na'],forced[solver+'_current_na'],3e-4)
            if not positive(r['elapsed_s']):
                raise ValueError('invalid fixed timing')
            elapsed+=float(r['elapsed_s'])
            expected+=1
        s['replay_s']=elapsed
        s['replay_over_auto']=elapsed/s['auto_s']
    if len(replay)!=expected:
        raise ValueError('replay size mismatch')


def plot(path,curves,ru=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4.9))
    names=['Эталон ER + Пуассон','Выбор в каждой точке','Выбор на весь интервал'] if ru else [
        'ER + Poisson','Pointwise selection','Interval selection']
    for ax,name in zip(axes,['W_edge','Pt_edge']):
        for policy,field,title,color,style in [
                ('pointwise','reference_g_na_v',names[0],'#8c9aaa','-',),
                ('pointwise','g_na_v',names[1],'#be4c21','o--'),
                ('interval','g_na_v',names[2],'#006690','s:')]:
            data=[r for r in curves if r['policy']==policy and r['study']==name]
            if data:
                ax.plot([r['voltage_v'] for r in data],[r[field] for r in data],style,
                        color=color,label=title,lw=3 if field=='reference_g_na_v' else 1.8,
                        markersize=5,markerfacecolor='white')
        p,_,tol=CASES[name]
        units='нм' if ru else 'nm'
        ax.set_title(f'{p.metal}   ·   R = {p.radius_nm:g} {units}   ·   d = {p.gap_nm:g} {units}   ·   {tol:.0%}')
        ax.set_xlabel('Напряжение, В' if ru else 'Voltage (V)')
        ax.set_ylabel('dI/dV, нА/В' if ru else 'dI/dV (nA/V)')
        ax.axhline(0,color='#68778a',lw=.8)
        ax.grid(alpha=.15)
        ax.spines[['top','right']].set_visible(False)
        ax.ticklabel_format(useOffset=False,axis='x')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False)
    fig.suptitle('MV-09E   /   Наклон ВАХ вблизи смены модели' if ru else
                 'MV-09E   /   Differential conductance near a model switch',fontsize=15)
    fig.tight_layout(rect=(0,.08,1,.97))
    fig.savefig(path,dpi=160)
    plt.close(fig)


def report(base,out,limits=None,workers=None):
    raw=read(base/'stencils.csv')
    scores,curves,summary=evaluate(raw,read(base/'automatic.csv'),limits)
    if workers is not None:
        from mv09e_sweep import replay
        replay(out,workers,summary)
    if limits is None or workers is not None:
        source=out if workers is not None else base
        timing(raw,read(source/'replay.csv') if any(r['selected']!='none' for r in summary) else [],summary)
    out.mkdir(parents=True,exist_ok=True)
    for name,data in [('scores',scores),('curves',curves),('intervals',summary)]:
        write(out/(name+'.csv'),data)
    plot(out/'intervals.png',curves)
    totals=dict(intervals=len(summary),decisions=dict(Counter(r['selected'] for r in summary)),
                status=dict(Counter(r['reason'] for r in summary)))
    (out/'summary.json').write_text(json.dumps(totals,indent=2,allow_nan=False)+'\n')
    print(totals)
    return summary
