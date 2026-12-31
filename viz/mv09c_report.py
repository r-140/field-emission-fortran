"""Cross-check live MV-09C decisions, profiles and matched voltage stencils."""
from dataclasses import asdict
from collections import Counter
import json
import math
import numpy as np

from mv08b import read, LAWS
from mv08b_report import write, positive, SOLVERS
from mv08b2_report import select
from mv08b5_report import require
from mv08b6 import ARCHIVE as PRIOR, MATERIALS, ASPECT, LIMIT, voltage
from mv09a import gate, MARGIN, residual_limits
from mv09a_report import probe_fields
from mv09b import ARCHIVE as LAW_ARCHIVE, CURVED, REFERENCE, RESERVE, choose, Point
from mv09b_report import match, replay
from mv09c import TOLS, remaining, combined
from mv09c_sweep import H, STEPS, STANDARD, FINE, CASES


def decompose(candidate,law_p,er_s,reference,tol=LIMIT):
    """Signed errors and both exact log paths to ER + Poisson."""
    if any(positive(x) is None for x in (candidate,law_p,er_s,reference)):
        raise ValueError('invalid current')
    a=math.log(law_p/reference)
    b=math.log(candidate/law_p)
    c=math.log(er_s/reference)
    d=math.log(candidate/er_s)
    net=math.log(candidate/reference)
    require(a+b,net)
    require(c+d,net)
    ok=abs(candidate/reference-1)<=tol
    # Compare each individual shortcut with ER + Poisson. The signed
    # interaction measures how the space-charge response changes with law.
    return dict(relative_error=candidate/reference-1,log_total=net,
                log_law_p=a,log_vacuum_at_law=b,log_vacuum_er=c,log_law_at_solver=d,
                log_interaction=b-c,opposing=a*b<0,
                masked=ok and a*b<0 and abs(law_p/reference-1)>tol and abs(er_s/reference-1)>tol)


def archived(rows,probes):
    data=list(replay(rows,probes))
    for p in data:
        if p['solver']!='poisson':
            continue
        coords={k:p[k] for k in ('radius_nm','gap_nm','metal','field_v_nm')}
        lap=select(data,**coords,solver='laplace')
        yield coords,{'laplace':lap,'poisson':p}


def branches(groups):
    for coords,group in groups:
        for solver,r in group.items():
            for law in LAWS:
                currents=[r[law+'_na'],group['poisson'][law+'_na'],
                          r[REFERENCE+'_na'],group['poisson'][REFERENCE+'_na']]
                yield dict(**coords,solver=solver,law=law,current_na=currents[0],
                           **decompose(*currents))


def joint(rows,groups,prior):
    if len(rows)!=len(groups)*len(TOLS):
        raise ValueError('incomplete automatic study')
    for coords,group in groups:
        p=group['poisson']
        for tol in TOLS:
            r=select(rows,**coords,tolerance=tol)
            law,why=choose(p['estimate'],tol)
            cost=p['estimate']+RESERVE if law==CURVED else 0.
            budget=remaining(tol,cost)
            old=select(prior,radius_nm=coords['radius_nm'],gap_nm=coords['gap_nm'],
                       nominal_first_ring_v_nm=coords['field_v_nm'],metal=coords['metal'],law=law)
            probe=probe_fields(old)
            independent=gate(probe,tol)[0]
            naive='laplace' if independent=='within_limit' else 'poisson'
            reason,estimate=gate(probe,budget) if budget>MARGIN else ('tight_tolerance',None)
            solver='laplace' if reason=='within_limit' else 'poisson'
            field_cost=estimate+MARGIN if solver=='laplace' else 0.
            predicted=combined(cost,field_cost)
            match(r,status='ok',scope='total_vs_er_poisson',study=old['study'],
                  requested_solver='auto',requested_law='auto',law=law,solver=solver,
                  law_reason=why,solver_reason=reason,law_cost=cost,
                  voltage_v=float(old['voltage_v']),phi_ev=float(old['phi_ev']),
                  solver_budget=budget)
            # B.6 currents are rounded independently to twelve significant
            # digits. Allow absolute rounding loss when subtracting unity.
            for k,x in [('joint_estimate',predicted),('solver_cost',field_cost),('estimate',estimate)]:
                if x is not None and not math.isclose(float(r[k]),x,abs_tol=2e-11,rel_tol=1e-9):
                    raise ValueError('inconsistent '+k)
            if tol>LIMIT:
                require(r['law_estimate'],p['estimate'])
            if predicted>tol+1e-12 or not positive(r['elapsed_s']):
                raise ValueError('invalid budget or timing')
            if solver=='poisson':
                for k,limit in residual_limits(float(r['voltage_v'])).items():
                    if not 0<=float(r[k])<=limit:
                        raise ValueError('bad closure '+k)
            elif int(r['iterations'])!=0:
                raise ValueError('unexpected closure')
            require(r['current_na'],group[solver][law+'_na'],1e-6)
            ref=p[REFERENCE+'_na']
            direct=float(r['current_na'])/ref-1
            naive_error=group[naive][law+'_na']/ref-1
            yield dict(**coords,tolerance=tol,law=law,solver=solver,
                       law_cost=cost,remaining=budget,field_cost=field_cost,
                       estimated_budget=predicted,actual_error=direct,
                       false_accept=abs(direct)>tol,independent_solver=naive,
                       independent_error=naive_error,independent_failure=abs(naive_error)>tol,
                       reference_na=ref,current_na=float(r['current_na']))


def check_roots(trials,tight):
    if len(tight)!=4 or {int(r['mesh']) for r in trials}!={32,48}:
        raise ValueError('missing root checks')
    roots={}
    for name,c in [('match',STANDARD),('refined',FINE)]:
        pts=[r for r in trials if int(r['mesh'])==c.mesh]
        root=select(pts,is_root='True')
        f=float(root['field_v_nm'])
        for r in pts:
            match(r,groups=c.groups,voltage_v=voltage(3.,10.,float(r['field_v_nm'])))
            if abs(float(r['log_ratio'])-math.log(float(r['fn_l_na'])/float(r['er_p_na'])))>2e-10:
                raise ValueError('inconsistent trial')
        for side in (-1,1):
            bracket=[x for x in pts if abs(float(x['field_v_nm'])-f-side*.001)<1e-8]
            if len(bracket)!=1 or side*float(bracket[0]['log_ratio'])>=0:
                raise ValueError('invalid local bracket')
        if abs(float(root['log_ratio']))>1e-7:
            raise ValueError('unresolved equality')
        for law in ('fn',REFERENCE):
            t=select(tight,mesh=c.mesh,law=law)
            match(t,groups=c.groups,tolerance=1e-8,status='ok',voltage_v=float(root['voltage_v']))
            if not all(0<=float(t[k])<1e-8 for k in ('current_residual','charge_residual','flight_residual')):
                raise ValueError('invalid tight check')
            require(t['laplace_na'],root['fn_l_na' if law=='fn' else 'er_l_na'],1e-7)
            if law==REFERENCE:
                require(t['poisson_na'],root['fn_l_na'],1e-7)
        roots[name]=Point(3.,10.,'Pt',f)
    return roots


def derivative(currents,v,h=H):
    # With x = log(V/V0), dI/dV = (dI/dx)/V0 at the central bias.
    small=(currents[1]-currents[-1])/(2*h*v)
    large=(currents[2]-currents[-2])/(4*h*v)
    fine=(4*small-large)/3
    if not positive(fine):
        raise ValueError('invalid conductance')
    return fine,abs(small-large)/fine


def vector(row,key,n):
    x=np.array(json.loads(row[key]),float)
    if x.shape!=(n,) or not np.isfinite(x).all():
        raise ValueError('bad profile '+key)
    return x


def stencil_results(rows,roots):
    design={**CASES,**roots}
    if len(rows)!=len(design)*len(LAWS)*len(STEPS):
        raise ValueError('incomplete voltage stencils')
    diagnostics=[]
    profiles=[]
    for name,p in design.items():
        control=FINE if name=='refined' else STANDARD
        n=3*control.mesh
        v=voltage(p.radius_nm,p.gap_nm,p.field_v_nm)
        block=[r for r in rows if r['study']==name]
        metrics={}
        density={}
        for law in LAWS:
            raw={j:select(block,law=law,step=j) for j in STEPS}
            for j,r in raw.items():
                bias=v*math.exp(j*H)
                match(r,**vars(control),status='ok',laplace_status='ok',poisson_status='ok',
                      voltage_v=bias,vacuum_v=bias,gap_nm=p.gap_nm,radius_nm=p.radius_nm,
                      metal=p.metal,height_nm=ASPECT*p.radius_nm,phi_ev=MATERIALS[p.metal],
                      bias_log_offset=j*H,nominal_first_ring_v_nm=p.field_v_nm*math.exp(j*H))
                for k in ('charge_residual','current_residual','flight_residual'):
                    if not 0<=float(r[k])<control.tolerance:
                        raise ValueError('failed stencil closure')
            center=raw[0]
            area=vector(center,'panel_area_nm2',n)
            rr=vector(center,'panel_r_nm',n)
            zz=vector(center,'panel_z_nm',n)
            if not np.all(area>0):
                raise ValueError('invalid panel area')
            if law==LAWS[0]:
                surface=np.array([area,rr,zz])
            elif not np.array_equal(surface,[area,rr,zz]):
                raise ValueError('different meridians')
            for s in SOLVERS:
                key=(law,s)
                current={j:float(r[s+'_current_na']) for j,r in raw.items()}
                slope,change=derivative(current,v)
                density[key]=vector(center,s+'_density_a_m2',n)
                if np.any(density[key]<0):
                    raise ValueError('negative density')
                require(sum(area*density[key])*1e-9,current[0])
                metrics[key]=dict(current_na=current[0],conductance_na_v=slope,
                    step_change=change,rms_nm=float(center[s+'_spot_rms_nm']),
                    first_j_a_m2=density[key][0])
        ref=(REFERENCE,'poisson')
        base=metrics[ref]
        # Absolute integrated density difference and total variation of the
        # normalized annular current fractions separate scale and shape.
        q0=density[ref]*area*1e-9
        for (law,s),m in metrics.items():
            q=density[law,s]*area*1e-9
            errors=decompose(m['current_na'],metrics[law,'poisson']['current_na'],
                             metrics[REFERENCE,s]['current_na'],base['current_na'])
            diagnostics.append(dict(study=name,law=law,solver=s,voltage_v=v,
                **asdict(p),**m,**errors,slope_error=m['conductance_na_v']/base['conductance_na_v']-1,
                rms_error=m['rms_nm']/base['rms_nm']-1,
                density_l1=np.abs(q-q0).sum()/q0.sum(),
                shape_tv=.5*np.abs(q/q.sum()-q0/q0.sum()).sum()))
        for j in range(n):
            profiles.append(dict(study=name,panel=j+1,part='cap' if j<control.mesh else 'flank',
                r_nm=rr[j],z_nm=zz[j],area_nm2=area[j],
                **{f'{law}_{s}_a_m2':x[j] for (law,s),x in density.items()}))
    return diagnostics,profiles


def plot(out,rows,diag,profiles):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(left,right)=plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
    center=select(diag,study='match',law='fn',solver='laplace')
    cap=[p for p in profiles if p['study']=='match' and p['part']=='cap']
    angle=135*(np.arange(len(cap))+.5)/len(cap)
    for law,solver,c,label in [('fn','laplace','#ae5323','FN + Laplace'),
                               (REFERENCE,'poisson','#215490','ER + Poisson')]:
        pts=[select(rows,study='match',law=law,step=j) for j in sorted(STEPS)]
        x=[float(r['voltage_v']) for r in pts]
        y=[float(r[solver+'_current_na']) for r in pts]
        left.plot(x,y,'o-',color=c,label=label,lw=2,ms=5)
        right.plot(angle,[p[f'{law}_{solver}_a_m2']/1e6 for p in cap],
                   'o-',ms=3,color=c,label=label,lw=2)
    left.axvline(center['voltage_v'],color='#708090',ls='--',lw=1)
    left.set(title='Same total current, different slopes',
             xlabel='Vacuum voltage (V)',ylabel='Total current (nA)')
    right.set(title='Surface density at the crossing',
              xlabel='Polar angle from apex (degrees)',ylabel='Current density (MA/m²)',
              xlim=(0,95),ylim=(0,None))
    for ax in (left,right):
        ax.grid(alpha=.15)
        ax.legend(frameon=False,fontsize=9)
        ax.spines[['top','right']].set_visible(False)
    fig.suptitle('MV-09C   /   Pt   ·   R = 3 nm   ·   gap = 10 nm   ·   H/R = 400')
    fig.supxlabel('Markers show calculated points. The right panel shows the first 95° of the 135° cap.',fontsize=9)
    fig.savefig(out/'crossing.png',dpi=165)
    plt.close(fig)


def report(base,out):
    old=read(PRIOR/'runs.csv')
    groups=list(archived(old,read(LAW_ARCHIVE/'probes.csv')))
    table=list(branches(groups))
    routes=list(joint(read(base/'automatic.csv'),groups,old))
    roots=check_roots(read(base/'root_trials.csv'),read(base/'tight.csv'))
    rows=read(base/'stencils.csv')
    diag,profiles=stencil_results(rows,roots)
    summary=dict(archive_branches=len(table),live_choices=len(routes),paired_solves=len(rows),
                 stencil_branches=len(diag),masked_archive=sum(r['masked'] for r in table),
                 masked_stencils=sum(r['masked'] for r in diag),
                 max_slope_step_change=max(r['step_change'] for r in diag),budgets=[])
    for tol in TOLS:
        at=[r for r in routes if r['tolerance']==tol]
        summary['budgets'].append(dict(tolerance=tol,
            choices=dict(Counter(r['law']+'+'+r['solver'] for r in at)),
            max_error=max(abs(r['actual_error']) for r in at),
            failures=sum(r['false_accept'] for r in at),
            independent_failures=sum(r['independent_failure'] for r in at)))
    out.mkdir(parents=True,exist_ok=True)
    for name,records in [('decomposition',table),('selection',routes),
                         ('diagnostics',diag),('density',profiles)]:
        write(out/(name+'.csv'),records)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    plot(out,rows,diag,profiles)
    print(summary)
    return summary
