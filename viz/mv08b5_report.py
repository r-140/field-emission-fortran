"""Rebuild geometry, reserved-case and validation summaries from raw pairs."""
import json
import math
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from mv08b import read, ROOT, LAWS, BASE
from mv08b_report import write, model_value, SCORED, SOLVERS
from mv08b2_report import select
from mv08b5 import TRAIN,HOLDOUT,RADII,ASPECTS,GAP,NOMINAL,bias
from mv08b5_crossing import LEVELS
from ev03_reference import PHI


def require(x,y,tol=1e-9):
    if not math.isclose(float(x),float(y),rel_tol=tol,abs_tol=1e-12):
        raise ValueError(f'comparison mismatch {x} vs {y}')


def audit(rows):
    if len(rows)!=(len(TRAIN)+len(HOLDOUT))*len(LAWS):
        raise ValueError('incomplete geometry grid')
    for radius,aspect in TRAIN+HOLDOUT:
        voltage=bias(radius,aspect)
        for law in LAWS:
            r=select(rows,radius_nm=radius,aspect=aspect,law=law)
            if (r['method']!='gauss' or r['bias_condition']!='fixed_vacuum'
                    or r['study']!=('grid' if (radius,aspect) in TRAIN else 'holdout')
                    or r['status']!='ok'):
                raise ValueError('unresolved or mismatched case '+r['run_id'])
            for k,value in dict(**vars(BASE),phi_ev=PHI,height_nm=radius*aspect,
                                gap_nm=GAP,voltage_v=voltage,vacuum_v=voltage,
                                nominal_first_ring_v_nm=NOMINAL,laplace_first_ring_v_nm=NOMINAL).items():
                require(r[k],value)
            for k,limit in dict(charge_residual=BASE.tolerance,current_residual=BASE.tolerance,
                               flight_residual=BASE.tolerance,position_residual_nm=.01*BASE.soft_nm,
                               max_moment_residual=1e-10,energy_error_v=5e-5*voltage,
                               uncovered_fraction=.005,boundary_residual_v=1e-8).items():
                if not 0<=float(r[k])<=limit:
                    raise ValueError('invalid residual '+k)
            for s in SOLVERS:
                if any(model_value(r,s,m) is None for m in SCORED):
                    raise ValueError('invalid observable')
            flux=np.array(json.loads(r['poisson_group_flux_profile']))
            radius_hit=np.array(json.loads(r['poisson_impact_profile']))
            require(flux.sum(),r['poisson_collected_na'])
            require(np.sqrt(np.average(radius_hit**2,weights=flux)),r['poisson_spot_rms_nm'])
    # Direct equivalence to the B.4 calibration point, all eight branches.
    old=read(ROOT/'experiments/mv08b4/gap20/runs.csv')
    for law in LAWS:
        a=select(rows,radius_nm=4,aspect=400,law=law)
        b=select(old,metal='W_Li',law=law)
        for solver in SOLVERS:
            for m in SCORED:
                require(model_value(a,solver,m),model_value(b,solver,m),1e-6)


def interpolator(grid,law,solver):
    # A local log-current interpolation, with no extrapolation or holdout fit.
    if any(r['study']!='grid' for r in grid):
        raise ValueError('holdout leakage')
    currents=[[model_value(select(grid,radius_nm=r,aspect=a,law=law),solver,'current_na')
               for a in ASPECTS] for r in RADII]
    f=RegularGridInterpolator((np.log(RADII),ASPECTS),np.log(currents),bounds_error=True)
    return lambda r,a: math.exp(f([[math.log(r),a]])[0])


def validate_predictions(rows):
    grid=[r for r in rows if r['study']=='grid']
    out=[]
    for law in LAWS:
        lp,pp=[interpolator(grid,law,s) for s in SOLVERS]
        for r,a in HOLDOUT:
            row=select(rows,radius_nm=r,aspect=a,law=law)
            l,p=[model_value(row,s,'current_na') for s in SOLVERS]
            predicted=lp(r,a)/pp(r,a)-1
            actual=l/p-1
            out.append(dict(law=law,radius_nm=r,aspect=a,laplace_na=l,poisson_na=p,
                predicted_laplace_na=lp(r,a),predicted_poisson_na=pp(r,a),
                rel_l=lp(r,a)/l-1,rel_p=pp(r,a)/p-1,
                predicted_excess=predicted,actual_excess=actual,
                predicted_pass=abs(predicted)<=.05,actual_pass=abs(actual)<=.05))
    return out


def audit_roots(roots,trials):
    if len(roots)!=len(LEVELS) or sum(int(r['solves']) for r in roots)!=len(trials):
        raise ValueError('incomplete crossings')
    for n,g in LEVELS:
        ref=select(roots,mesh=n,groups=g)
        raw=[r for r in trials if int(r['mesh'])==n and int(r['groups'])==g]
        if len(raw)!=int(ref['solves']) or ref['status']!='bracket_verified':
            raise ValueError('unverified crossing')
        for r in raw:
            if r['status']!='ok' or r['law']!='energy_resolved':
                raise ValueError('invalid trial')
            require(r['aspect'],400)
            require(r['height_nm'],400*float(r['radius_nm']))
            require(r['gap_nm'],GAP)
            require(r['tolerance'],5e-5)
            require(r['voltage_v'],bias(float(r['radius_nm']),400.))
            if not (0<=float(r['charge_residual'])<5e-5 and
                    0<=float(r['position_residual_nm'])<.0025*BASE.soft_nm):
                raise ValueError('unresolved stationary trial')
            require(r['error'],float(r['laplace_current_na'])/float(r['poisson_current_na'])-1)
        for x,e in [('lo_nm','lo_error'),('radius_nm','error'),('hi_nm','hi_error')]:
            require(select(raw,radius_nm=float(ref[x]))['error'],ref[e])
        require(select(raw,radius_nm=float(ref['radius_nm']))['voltage_v'],ref['voltage_v'])
        if not (float(ref['lo_nm'])<float(ref['radius_nm'])<float(ref['hi_nm'])
                and float(ref['lo_error'])<.05<float(ref['hi_error'])
                and abs(float(ref['error'])-.05)<1e-6):
            raise ValueError('invalid 5% bracket')


def checks(rows,tr,bar):
    er=[r for r in rows if r['law']=='energy_resolved']
    if len(tr)!=16 or len(bar)!=26:
        raise ValueError('incomplete checks')
    for r in er:
        for dx in ([2e-4,1e-4] if float(r['aspect'])==400 else [2e-4]):
            t=select(tr,run_id=r['run_id'],dx_nm=dx)
            if not (float(t['energy_v'])<.001 and float(t['position_nm'])<1e-4
                    and float(t['charge_residual'])<1e-5 and float(t['boundary_v'])<1e-8):
                raise ValueError('invalid stationary solution')
            for k in ('poisson_current_na','poisson_first_ring_v_nm','poisson_spot_rms_nm',
                      'poisson_weighted_flight_fs','charge_electrons'):
                if abs(float(t[k])/float(r[k])-1-float(t['rel_'+k]))>1e-9:
                    raise ValueError('wrong transport comparison')
        for j in (1,8):
            b=select(bar,run_id=r['run_id'],panel=j)
            for k,metric in [('action','action'),('mg','mg_a_m2'),('er','er_a_m2')]:
                if abs(float(b['dense_'+metric])/float(b[metric])-1-float(b['rel_'+k]))>1e-9:
                    raise ValueError('wrong barrier comparison')


def draw(out,rows,roots,trials):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,(left,right)=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    names=['FN','Planar MG','Curved MG','Energy resolved']
    colors=['#697588','#c45122','#00816e','#294797']
    for law,name,color,marker in zip(LAWS,names,colors,'os^D'):
        current=[model_value(select(rows,law=law,aspect=400,radius_nm=r),
                             'poisson','current_na')/1000 for r in RADII]
        left.semilogy(RADII,current,marker=marker,label=name,color=color)
    left.set(title='Poisson current at H/R = 400',ylabel='Current (µA)')
    left.legend(frameon=False,fontsize=9)
    er=[r for r in rows if r['law']=='energy_resolved']
    for study,color,marker,label in [('grid',colors[2],'o','Grid'),('holdout',colors[1],'D','Held out')]:
        pts=[r for r in er if r['study']==study]
        right.scatter([float(r['radius_nm']) for r in pts],
                      [100*(model_value(r,'laplace','current_na')/
                      model_value(r,'poisson','current_na')-1) for r in pts],
                      marker=marker,color=color,label=label,zorder=3)
    pts=[r for r in trials if int(r['mesh'])==32 and int(r['groups'])==6]
    pts.sort(key=lambda r:float(r['radius_nm']))
    right.plot([float(r['radius_nm']) for r in pts],[100*float(r['error']) for r in pts],
               lw=1.2,color=colors[3],label='Direct scan, H/R = 400')
    right.axhline(5,ls='--',lw=1,color='#555555')
    x=[float(r['radius_nm']) for r in roots]
    right.axvspan(min(x),max(x),color='#c45122',alpha=.3)
    right.annotate(f'5% at {min(x):.2f}–{max(x):.2f} nm',xy=(np.mean(x),5),xytext=(4.65,3.0),
                   arrowprops=dict(arrowstyle='->',color='#555555'),fontsize=9)
    right.set(title='Energy-resolved emission',ylabel='Laplace excess over Poisson (%)')
    right.legend(frameon=False,fontsize=9)
    for ax in (left,right):
        ax.grid(alpha=.18)
        ax.set_xlabel('Apex radius R (nm)')
    fig.suptitle('MV-08B.5   /   W   ·   gap 20 nm   ·   nominal vacuum field 8 V/nm')
    fig.savefig(out/'geometry.png',dpi=165)
    plt.close(fig)


def report(base,out):
    rows,tr,bar,roots,trials=[read(base/(name+'.csv')) for name in
                             ('runs','transport','barriers','crossings','trials')]
    audit(rows)
    audit_roots(roots,trials)
    checks(rows,tr,bar)
    pred=validate_predictions(rows)
    data=[]
    for r in rows:
        rec={k:r[k] for k in ('study','radius_nm','aspect','height_nm','voltage_v','law')}
        for m in SCORED:
            l,p=[model_value(r,s,m) for s in SOLVERS]
            rec['laplace_'+m]=l
            rec['poisson_'+m]=p
            rec['relative_excess_'+m.removesuffix('_nm2').removesuffix('_na').removesuffix('_v_nm').removesuffix('_nm')]=l/p-1
        data.append(rec)
    def peak(table,k):
        values=[abs(float(r[k])) for r in table]
        if not np.all(np.isfinite(values)):
            raise ValueError('nonfinite '+k)
        return max(values)
    x=[float(r['radius_nm']) for r in roots]
    summary=dict(pairs=len(rows),holdout_pairs=len(pred),transport=len(tr),barriers=len(bar),
                 crossings=len(roots),trial_pairs=len(trials),radius_range_nm=[min(x),max(x)],
                 transport_max={k:peak(tr,k) for k in tr[0] if k.startswith('rel_') or k=='energy_v'},
                 barrier_max={k:peak(bar,k) for k in bar[0] if k.startswith(('rel_','step_'))},
                 holdout={})
    for law in LAWS:
        subset=[r for r in pred if r['law']==law]
        summary['holdout'][law]=dict(max_rel_l=peak(subset,'rel_l'),max_rel_p=peak(subset,'rel_p'),
            disagreements=sum(r['predicted_pass']!=r['actual_pass'] for r in subset),
            direct_pass=sum(r['actual_pass'] for r in subset))
    out.mkdir(parents=True,exist_ok=True)
    write(out/'geometry.csv',data)
    write(out/'predictions.csv',pred)
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    draw(out,rows,roots,trials)
    print(summary)
    return summary
