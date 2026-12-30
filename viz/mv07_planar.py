"""MV-07A: continuum cancellation search in classical and ideal relativistic diodes."""
import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from ev03 import write_csv
from ev03_reference import Q
from ev06_planar import CL, log_emission, solve_planar, transport_ratio
from ev04c_supply import planar_supply
from mv06_planar import MATERIALS,GAPS,MIN_FIELD,MAX_FIELD,MAX_VOLTAGE,upper_field
from mv07_transport import (REST_V,solve_relativistic,poisson_coefficient,width_residual,
                            conservation)

# The inherited material work functions [eV] are in MV-06A (not new fits).
EXT_GAPS=(5,20,100,500,1000,2000,5000,10000,15000,20000,30000,50000,
          80000,100000,200000,500000,1000000)
EXT_V=1e6  # ideal model study cap, not a practical vacuum breakdown rating
SN_LIMIT=.95  # keep the nominal field below barrier suppression
TOLS=(.01,.05,.10,.20)


def matching_theta(field,phi):
    # At exact cancellation J_PM = J_LF. The MG cathode field is reduced
    # from F_L by theta so that its logarithmic emission equals elementary FN.
    target=log_emission(field,phi,'fn')
    return brentq(lambda t:log_emission(t*field,phi,'planar_mg')-target,1e-12,1.,
                  xtol=1e-14),target


def classical_match_log_gap(field,phi):
    theta,lf=matching_theta(field,phi)
    # J_CL = CL F_L^(3/2)/sqrt(d_m). Invert at J_P=J_LF in log space.
    return 2*(np.log(CL)+1.5*np.log(field*1e9)+np.log(transport_ratio(theta))-lf)+np.log(1e9)


def relativistic_match_gap(field,phi,lo=5.,hi=1e6,order=64):
    theta,lf=matching_theta(field,phi)
    j=np.exp(lf)
    # At fixed nominal F and fixed J, p(V U) increases with d (V=F*d)
    # and decreases the normalized integrated width strictly monotonically.
    def residual(logd):
        v=field*np.exp(logd)
        return width_residual(1-theta,poisson_coefficient(j,field,v),v,order)
    a,b=np.log(lo),np.log(hi)
    ra,rb=residual(a),residual(b)
    if ra<0: return None,'below_gap_domain'
    if rb>0: return None,'above_gap_domain'
    return float(np.exp(brentq(residual,a,b,xtol=1e-12))),'root'


def compare(field,gap,phi,mode,order=64):
    # Both Laplace branches are at the same F=V/d, and each Poisson
    # branch solves with its own emission current and charge.
    solver=solve_planar if mode=='classical' else lambda v,d,p,l:solve_relativistic(v,d,p,l,order)
    fn=solver(field*gap,gap,phi,'fn')
    mg=solver(field*gap,gap,phi,'planar_mg')
    lf,lm,pf,pm=fn['log_laplace'],mg['log_laplace'],fn['log_poisson'],mg['log_poisson']
    g=lf-pm
    flags={}
    for tol in TOLS:
        pct=int(tol*100)
        flags[f'fn_pass_mg_fail_{pct}pct']=bool(fn['relative_error']<=tol and mg['relative_error']>tol)
        # Signed barrier/vacuum terms oppose one another. Each separate
        # approximation must fail before the combined pass is cancellation.
        flags[f'cancellation_candidate_{pct}pct']=bool(abs(np.expm1(g))<=tol and
            (lf-lm)*(lm-pm)<0 and abs(np.expm1(lf-lm))>tol and abs(np.expm1(lm-pm))>tol)
    return dict(log_lf=lf,log_lm=lm,log_pf=pf,log_pm=pm,g=g,relative_error=abs(np.expm1(g)),
                log_barrier_laplace=lf-lm,log_vacuum_mg=lm-pm,
                log_vacuum_fn=lf-pf,log_barrier_poisson=pf-pm,
                interaction=(pm-pf)-(lm-lf),fn_current_error=fn['relative_error'],
                mg_current_error=mg['relative_error'],theta_fn=fn['theta'],theta_mg=mg['theta'],
                mg_field_error=mg['field_deficit']/(1-mg['field_deficit']),
                fn_field_error=fn['field_deficit']/(1-fn['field_deficit']),**flags)


def scan(fun,lo,hi,n):
    """Sign roots plus local extrema, including possible tangencies."""
    xs=np.linspace(lo,hi,n)
    ys=[fun(float(x)) for x in xs]
    # Refine sampled local extrema; include those extrema as bracket nodes
    # so a double crossing between adjacent samples is not silently discarded.
    nodes=list(zip(xs,ys))
    for k in range(1,len(xs)-1):
        a,b,c=ys[k-1:k+2]
        if (b<=a and b<c) or (b>=a and b>c) or (b<a and b<=c) or (b>a and b>=c):
            sign=1 if b<=min(a,c) else -1
            r=minimize_scalar(lambda x:sign*fun(x),bounds=(xs[k-1],xs[k+1]),
                              method='bounded',options={'xatol':1e-10})
            if r.success: nodes.append((r.x,fun(r.x)))
    return sorted(nodes)


def crossings(fun,nodes,target=0.):
    roots=[]
    for (a,ga),(b,gb) in zip(nodes[:-1],nodes[1:]):
        if abs(ga-target)<1e-10: roots.append(float(a))
        if (ga-target)*(gb-target)<0:
            roots.append(brentq(lambda x:fun(x)-target,a,b,xtol=1e-11))
    if abs(nodes[-1][1]-target)<1e-10: roots.append(float(nodes[-1][0]))
    unique=[]
    for x in sorted(roots):
        if not unique or abs(x-unique[-1])>1e-7: unique.append(x)
    return unique


def intervals(fun,nodes,tol,lo,hi):
    lower,upper=np.log1p(-tol),np.log1p(tol)
    edges=sorted(set([lo,hi]+crossings(fun,nodes,lower)+crossings(fun,nodes,upper)))
    result=[]
    for a,b in zip(edges[:-1],edges[1:]):
        if lower<=fun((a+b)/2)<=upper:
            if result and abs(result[-1][1]-a)<1e-8: result[-1]=(result[-1][0],b)
            else: result.append((a,b))
    return result


def bounds(mode,gap,phi):
    if mode=='classical': return MIN_FIELD,upper_field(gap,phi)
    return MIN_FIELD,min(SN_LIMIT*phi**2/(4*Q),EXT_V/gap)


def scan_case(mode,material,phi,gap,n=81):
    lo,hi=bounds(mode,gap,phi)
    @lru_cache(maxsize=None)
    def pred(f): return compare(float(f),gap,phi,mode)
    def fun(f): return pred(float(f))['g']
    # Two independent bias sampling densities; the root values are always
    # direct solves, not interpolated archived currents.
    coarse=scan(fun,lo,hi,(n+1)//2)
    fine=scan(fun,lo,hi,n)
    roots=crossings(fun,fine)
    old=crossings(fun,coarse)
    if len(roots)!=len(old) or any(abs(a-b)>1e-6 for a,b in zip(roots,old)):
        raise RuntimeError(f'unresolved root refinement {mode} {material} {gap}')
    closest=roots[0] if roots else min(fine,key=lambda x:abs(np.expm1(x[1])))[0]
    best=pred(float(closest))
    meta=dict(mode=mode,material=material,phi_ev=phi,gap_nm=gap)
    summary=dict(meta,field_lo_v_nm=lo,field_hi_v_nm=hi,voltage_hi_v=gap*hi,
                 root_count=len(roots),closest_field_v_nm=closest,closest_voltage_v=gap*closest,
                 **best)
    rows=[];widths=[];samples=[];checks=[]
    for i,f in enumerate(roots):
        p=pred(f);v=f*gap
        # Independently solve the inverted critical-gap condition and
        # verify the full relativistic branch at twice quadrature order.
        if mode=='classical': dstar=np.exp(classical_match_log_gap(f,phi))
        else:
            dstar,status=relativistic_match_gap(f,phi,order=128)
            if status!='root': raise RuntimeError('missing inverse root')
        finep=compare(f,gap,phi,mode,128)
        local=f*p['theta_mg']
        # EV-04C reference is nonlinear energy integration + Kemble;
        # solve its own Poisson charge separately, never relabel MG as it.
        q=planar_supply(local,phi)
        local_error=np.expm1(log_emission(local,phi,'planar_mg')-(q.log_mg+np.log(q.ratios[3])))
        if mode=='relativistic_ideal':
            er=solve_relativistic(v,gap,phi,'energy_resolved',128)
            width,charge,flight,sheet=conservation(v,gap,p['theta_mg'],np.exp(p['log_pm']))
        else:
            er=solve_planar(v,gap,phi,'energy_resolved')
            from mv06_planar import conservation as classical_checks
            j=np.exp(p['log_pm'])/solve_planar(v,gap,phi,'planar_mg')['jcl_a_m2']
            width,charge=classical_checks(v,gap,p['theta_mg'],j)
            flight=sheet=np.nan
        # Bias/gap/work-function perturbations hold the other parameters
        # fixed. This is a local sensitivity pilot, not a device tolerance.
        sensitivity={}
        for name,ff,dd,pp in [('bias_minus',f*.99,gap,phi),('bias_plus',f*1.01,gap,phi),
                                ('gap_minus',f/.99,gap*.99,phi),('gap_plus',f/1.01,gap*1.01,phi),
                                ('phi_minus',f,gap,phi-.05),('phi_plus',f,gap,phi+.05)]:
            # Do not silently use perturbations outside the chosen nominal SN/voltage range.
            a,b=bounds(mode,dd,pp)
            sensitivity[name+'_signed_error']=float(np.expm1(compare(ff,dd,pp,mode)['g'])) if a<=ff<=b else np.nan
        row=dict(meta,root_index=i+1,field_v_nm=f,voltage_v=v,scaled_nominal_field=4*Q*f/phi**2,
                 mg_cathode_field_v_nm=local,mg_local_error_vs_energy_resolved=local_error,
                 log_p_energy_resolved=er['log_poisson'],
                 fn_laplace_error_vs_p_energy_resolved=np.expm1(p['log_lf']-er['log_poisson']),
                 classical_g_at_same_bias=compare(f,gap,phi,'classical')['g'],
                 **p,**sensitivity)
        rows.append(row)
        check=dict(meta,root_index=i+1,field_v_nm=f,root_log_residual=p['g'],
                   inverse_gap_relative_error=dstar/gap-1,quadrature_g_change=finep['g']-p['g'],
                   width_residual=width,gauss_charge_relative_residual=charge,
                   transit_time_s=flight,sheet_charge_c_m2=sheet)
        if max(abs(check[k]) for k in ('root_log_residual','inverse_gap_relative_error',
                    'quadrature_g_change','width_residual','gauss_charge_relative_residual'))>1e-8:
            raise RuntimeError(f'root validation failed {check}')
        checks.append(check)
    for tol in TOLS:
        i1=intervals(fun,coarse,tol,lo,hi);i2=intervals(fun,fine,tol,lo,hi)
        if len(i1)!=len(i2) or any(max(abs(a-c),abs(b-d))>1e-6 for (a,b),(c,d) in zip(i1,i2)):
            raise RuntimeError(f'unresolved interval {mode} {material} {gap} {tol}')
        if not i2:
            widths.append(dict(meta,tolerance=tol,status='no_pass_interval',
                               voltage_lo_v=np.nan,voltage_hi_v=np.nan,width_v=0.,lower_truncated=False,upper_truncated=False))
        for a,b in i2:
            widths.append(dict(meta,tolerance=tol,status='pass_interval',
                               voltage_lo_v=a*gap,voltage_hi_v=b*gap,width_v=(b-a)*gap,
                               lower_truncated=abs(a-lo)<1e-9,upper_truncated=abs(b-hi)<1e-9))
    # Archive fine-grid matched data for all observables, including failed cases.
    for f in np.linspace(lo,hi,n):
        samples.append(dict(meta,field_v_nm=f,voltage_v=f*gap,**pred(float(f))))
    return summary,rows,widths,samples,checks


def generate(out,n=81):
    summaries=[];roots=[];widths=[];samples=[];checks=[];curves=[]
    for material,phi in MATERIALS.items():
        # A continuous critical-gap locus complements the fixed-gap search.
        # The classical expression is formal outside the MV-06A voltage cap.
        for f in np.unique(np.r_[np.linspace(.25,8.,81),np.linspace(8.,SN_LIMIT*phi**2/(4*Q),81)]):
            logd=classical_match_log_gap(f,phi)
            d,status=relativistic_match_gap(f,phi)
            curves.append(dict(material=material,phi_ev=phi,field_v_nm=f,scaled_field=4*Q*f/phi**2,
                               log_classical_match_gap_nm=logd,log_classical_match_voltage_v=logd+np.log(f),
                               relativistic_gap_nm=d if d is not None else np.nan,
                               relativistic_voltage_v=f*d if d is not None else np.nan,
                               status=status if d is None or f*d<=EXT_V else 'above_voltage_cap'))
        for mode,gaps in [('classical',GAPS),('relativistic_ideal',EXT_GAPS)]:
            for gap in gaps:
                s,r,w,p,c=scan_case(mode,material,phi,gap,n)
                summaries.append(s);roots.extend(r);widths.extend(w);samples.extend(p);checks.extend(c)
            print(material,mode,'completed',flush=True)
    for name,rows in [('cases',summaries),('roots',roots),('intervals',widths),
                      ('samples',samples),('checks',checks),('match-locus',curves)]:
        if not rows: raise RuntimeError('empty output '+name)
        write_csv(out/(name+'.csv'),rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/mv07'))
    parser.add_argument('--points',type=int,default=81)
    a=parser.parse_args()
    if a.points<21 or a.points%2!=1: parser.error('points must be odd and >=21')
    a.output.mkdir(parents=True,exist_ok=True)
    generate(a.output,a.points)


if __name__=='__main__': main()
