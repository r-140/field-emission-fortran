"""MV-06A: continuum classical planar validity boundaries at fixed voltage."""
import argparse
from pathlib import Path

import numpy as np
from scipy.constants import epsilon_0, elementary_charge, electron_mass
from scipy.optimize import brentq
from scipy.integrate import quad

from ev03 import write_csv
from ev03_reference import Q
from ev06_planar import CL, log_emission, solve_planar, transport_ratio

# Same EV-06A material inputs (not fitted): experiments/ev06/planar.csv.
MATERIALS = {'W_Li':4.5,'W':4.55,'Mo':4.6,'Pt':5.65}
LAWS = ('fn','planar_mg')
GAPS = (5,10,20,50,100,200,500,1000,2000,5000,10000)
LEVELS = (.01,.05,.10)
MIN_FIELD, MAX_FIELD, MAX_VOLTAGE = .25, 8., 5000.


def critical_gap_log_nm(field, phi, law, metric, tolerance):
    """log(d_critical/nm) at fixed nominal field F=V/d [V/nm]."""
    jl = log_emission(field,phi,law)
    if metric == 'current':
        # Relative error uses Poisson as denominator. Solve the emission
        # condition J_P = J_L/(1+epsilon) for the cathode field ratio theta.
        theta = brentq(lambda t:log_emission(t*field,phi,law)-jl+np.log1p(tolerance),
                       1e-12,1.,xtol=1e-14)
    elif metric == 'field':
        theta = 1/(1+tolerance)
    else:
        raise ValueError(metric)
    jp = log_emission(theta*field,phi,law)
    j = transport_ratio(theta)
    # J_CL = CL * F_SI**1.5 / sqrt(d_m); J_P/J_CL=j(theta).
    # Invert this exact relation in log space; no underflow at weak emission.
    return 2*(np.log(CL)+1.5*np.log(field*1e9)+np.log(j)-jp)+np.log(1e9)


def upper_field(gap,phi):
    return min(MAX_FIELD,MAX_VOLTAGE/gap,phi**2/(4*Q)*(1-1e-10))


def error_at(field,gap,phi,law,metric):
    r=solve_planar(field*gap,gap,phi,law)
    if metric=='current':
        return r['relative_error']
    # Preserve the weak field deficit, even when theta rounds to one.
    return r['field_deficit']/(1-r['field_deficit'])


def boundary(gap,phi,law,metric,tolerance):
    hi=upper_field(gap,phi)
    lo=MIN_FIELD
    # Search all sampled sign-change intervals, refine every crossing. Do
    # not treat unexamined voltages or a truncated interval as a pass.
    f=np.linspace(lo,hi,max(2,int(np.ceil((hi-lo)/.05))+1))
    logs=np.array([critical_gap_log_nm(x,phi,law,metric,tolerance)-np.log(gap) for x in f])
    roots=[]
    for a,b,fa,fb in zip(f[:-1],f[1:],logs[:-1],logs[1:]):
        if fa==0:
            roots.append(float(a))
        if fa*fb<0:
            roots.append(brentq(lambda x:critical_gap_log_nm(x,phi,law,metric,tolerance)-np.log(gap),a,b,xtol=1e-11))
    if logs[-1]==0:
        roots.append(float(f[-1]))
    roots=sorted(set(roots))
    intervals=[]
    for a,b in zip([lo]+roots,roots+[hi]):
        if a==b:
            continue
        mid=(a+b)/2
        intervals.append(dict(field_lo_v_nm=a,field_hi_v_nm=b,
                              status='pass' if critical_gap_log_nm(mid,phi,law,metric,tolerance)>=np.log(gap) else 'fail'))
    return roots,intervals


def conservation(v,d_nm,theta,j):
    """Independent first-integral reconstruction and Gauss/current balance."""
    d=d_nm*1e-9
    # Poisson first integral in U=V(x)/V(d); substitute U=t^4.
    den=lambda t:np.sqrt(theta*theta+16*j/9*t*t)
    width=quad(lambda t:4*t**3/den(t),0,1,epsabs=1e-12)[0]
    time=d*np.sqrt(electron_mass/(2*elementary_charge*v))*quad(
        lambda t:4*t/den(t),0,1,epsabs=1e-12)[0]
    # Surface charge per area [C/m²] from Gauss; rationalize difference.
    delta_anode=(16*j/9)/(den(1)+theta)
    sheet=epsilon_0*v/d*delta_anode
    flux=j*CL*v**1.5/d**2*time
    return width-1, (flux/sheet-1) if sheet>0 else np.nan


def generate(out):
    intervals=[];crossings=[];samples=[];checks=[]
    for material,phi in MATERIALS.items():
        for gap in GAPS:
            for law in LAWS:
                hi=upper_field(gap,phi)
                base=dict(material=material,phi_ev=phi,gap_nm=gap,law=law)
                for field in np.linspace(MIN_FIELD,hi,max(2,int(np.ceil((hi-MIN_FIELD)/.05))+1)):
                    r=solve_planar(field*gap,gap,phi,law)
                    samples.append(dict(base,field_v_nm=field,voltage_v=field*gap,**r,
                                        field_error=r['field_deficit']/(1-r['field_deficit'])))
                for metric in ('current','field'):
                    for tol in LEVELS:
                        meta=dict(base,metric=metric,tolerance=tol)
                        roots,parts=boundary(gap,phi,law,metric,tol)
                        for part in parts:
                            intervals.append(dict(meta,**part,
                                voltage_lo_v=part['field_lo_v_nm']*gap,
                                voltage_hi_v=part['field_hi_v_nm']*gap))
                        # Explicitly record the upper unexamined domain.
                        if hi<MAX_FIELD:
                            intervals.append(dict(meta,status='unsupported_voltage_or_barrier',
                                field_lo_v_nm=hi,field_hi_v_nm=MAX_FIELD,
                                voltage_lo_v=hi*gap,voltage_hi_v=MAX_FIELD*gap))
                        for root in roots:
                            r=solve_planar(root*gap,gap,phi,law)
                            direct=error_at(root,gap,phi,law,metric)
                            width,charge=conservation(root*gap,gap,r['theta'],r['j_poisson_over_cl'])
                            record=dict(meta,field_v_nm=root,voltage_v=root*gap,
                                        direct_error=direct,root_error=direct-tol)
                            crossings.append(record)
                            checks.append(dict(record,normalized_width_residual=width,
                                               gauss_charge_relative_residual=charge))
    for name,rows in [('planar-intervals',intervals),('planar-crossings',crossings),
                      ('planar-samples',samples),('planar-validation',checks)]:
        write_csv(out/(name+'.csv'),rows)
    if not checks or any(abs(r['root_error'])>1e-8 or abs(r['normalized_width_residual'])>1e-10
                         or abs(r['gauss_charge_relative_residual'])>1e-10 for r in checks):
        raise RuntimeError('Planar threshold or conservation cross-check failed')
    print(f'{len(samples)} samples, {len(intervals)} intervals, {len(checks)} validated roots')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/mv06'))
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    generate(args.output)


if __name__=='__main__':
    main()
