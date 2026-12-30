"""MV-07C/D: stability, slopes and independently balanced planar profiles."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.constants import c, elementary_charge, epsilon_0
from scipy.integrate import quad
from scipy.optimize import brentq

from ev03 import write_csv
from mv07_planar import (bounds,compare,scan,crossings,TOLS)
from mv07_transport import (REST_V,momentum,shape,rule,poisson_coefficient,solve_relativistic)

ROOT=Path(__file__).resolve().parents[1]
MODE='relativistic_ideal'
MODELS=('lf','lm','pf','pm')


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    write_csv(path,[{k:r.get(k,'') for k in keys} for r in rows])


def find_roots(gap,phi,points=81):
    """Refine the same fixed-gap bias search at two independent spacings."""
    lo,hi=bounds(MODE,gap,phi)
    @lru_cache(maxsize=None)
    def g(f):
        return compare(float(f),gap,phi,MODE)['g']
    coarse=crossings(g,scan(g,lo,hi,(points+1)//2))
    fine=crossings(g,scan(g,lo,hi,points))
    if len(coarse)!=len(fine) or any(abs(x-y)>1e-6 for x,y in zip(coarse,fine)):
        return [],'unresolved_refinement'
    return [f*gap for f in fine],'root' if fine else 'no_root_in_examined_domain'


def new_root(gap,phi,old_voltage):
    roots,status=find_roots(gap,phi)
    # Retain all roots, and identify the closest match to the original bias.
    closest=min(roots,key=lambda v:abs(v-old_voltage)) if roots else np.nan
    return roots,status,closest


def perturb(base,gap,phi,v):
    """No refitting: report mismatch at original voltage and new root shift."""
    old=base['voltage_v']
    lo,hi=bounds(MODE,gap,phi)
    field=v/gap
    valid=lo<=field<=hi
    direct=compare(field,gap,phi,MODE) if valid else None
    if gap==base['gap_nm'] and phi==base['phi_ev']:
        roots,status,closest=[old],'unchanged_geometry_and_material',old
    else:
        roots,status,closest=new_root(gap,phi,old)
    return dict(gap_updated_nm=gap,phi_updated_ev=phi,voltage_test_v=v,
                fixed_bias_status='resolved' if valid else 'outside_examined_domain',
                g=direct['g'] if direct else np.nan,
                signed_current_error=np.expm1(direct['g']) if direct else np.nan,
                root_status=status,root_count=len(roots),all_roots_v=';'.join(f'{r:.12g}' for r in roots),
                nearest_root_voltage_v=closest,
                root_shift_v=closest-old if roots else np.nan,
                root_relative_shift=closest/old-1 if roots else np.nan)


def slopes(v,gap,phi):
    """At fixed geometry and phi, differentiate log J with respect to log V."""
    # Three central steps; use Richardson extrapolation and record its
    # sensitivity rather than treating a difference estimate as an error bound.
    def centered(h,order=64):
        plus=compare(v*np.exp(h)/gap,gap,phi,MODE,order)
        minus=compare(v*np.exp(-h)/gap,gap,phi,MODE,order)
        return np.array([(plus['log_'+m]-minus['log_'+m])/(2*h) for m in MODELS])
    a,b,d=(centered(h) for h in (1e-3,5e-4,2.5e-4))
    r1=(4*b-a)/3
    r2=(4*d-b)/3
    q1=centered(5e-4,128)
    q2=centered(2.5e-4,128)
    q=(4*q2-q1)/3
    return q, np.maximum(abs(r2-r1),abs(q-r2))


def x_fraction(u,theta,s,v,order):
    """Invert the first-integral spatial coordinate (U=t^4 rescaling)."""
    _,u_nodes,w=rule(order)
    return float(u*np.sum(w/np.sqrt(theta*theta+s*shape(v,u*u_nodes))))


def profile(v,gap,theta,j,x,order=128):
    """Profile of a charged branch at normalized distance x; SI charge."""
    field=v/gap
    s=poisson_coefficient(j,field,v)
    u=np.array([0. if xx==0 else 1. if xx==1 else brentq(
        lambda z:x_fraction(z,theta,s,v,order)-xx,0.,1.,xtol=1e-15,rtol=1e-14)
                for xx in x])
    h=shape(v,u)
    factor=np.sqrt(theta*theta+s*h)
    a=v/REST_V*u
    # Local longitudinal velocity from relativistic energy; rho=-J/v.
    speed=c*np.sqrt(a*(2+a))/(1+a)
    rho=np.divide(-j,speed,out=np.full_like(speed,np.nan),where=speed>0)
    # Cell-integrated sheet charge magnitude from Gauss; rationalize
    # the field difference to avoid subtracting two almost equal slopes.
    q=epsilon_0*field*1e9*s*np.diff(h)/(factor[1:]+factor[:-1])
    # Independent residence time integration per cell (U=t^4).
    alpha=v/REST_V
    def integrand(t):
        return (4*t*(1+alpha*t**4)/
                (np.sqrt(alpha*(2+alpha*t**4))*np.sqrt(theta*theta+s*shape(v,t**4))))
    times=np.array([gap*1e-9/c*quad(integrand,aa**.25,bb**.25,epsabs=1e-12,epsrel=1e-12)[0]
                    for aa,bb in zip(u[:-1],u[1:])])
    q_flight=j*times
    return dict(u=u,field=field*factor,speed=speed,rho=rho,
                charge=np.r_[0.,np.cumsum(q)],cell_charge=np.r_[np.nan,q],
                cell_flight_charge=np.r_[np.nan,q_flight],
                flight_s=float(times.sum()),sheet_charge=float(q.sum()),
                charge_error=float(abs(q.sum()-q_flight.sum())/q.sum()),
                cell_charge_error=float(np.max(abs(q-q_flight)/q)))


def empty_profile(v,gap,j,x):
    # Laplace's source is zero by definition. The separate ballistic sheet
    # charge is what this approximation would have neglected for its own J.
    a=v/REST_V*x
    speed=c*np.sqrt(a*(2+a))/(1+a)
    density=np.divide(-j,speed,out=np.full_like(speed,np.nan),where=speed>0)
    flight=momentum(v)/(elementary_charge*(v/gap*1e9))
    return dict(u=x.copy(),field=np.full_like(x,v/gap),speed=speed,rho=np.zeros_like(x),
                ignored_density=density,charge=np.zeros_like(x),cell_charge=np.r_[np.nan,np.zeros(len(x)-1)],
                cell_flight_charge=np.full_like(x,np.nan),flight_s=float(flight),
                sheet_charge=0.,charge_error=np.nan,cell_charge_error=np.nan,
                ignored_sheet_charge=float(j*flight))


def run_case(root):
    gap,phi,old_v=map(float,(root['gap_nm'],root['phi_ev'],root['voltage_v']))
    # Prior CSV is rounded: refine around its recorded root before comparing.
    lo,hi=bounds(MODE,gap,phi)
    f0=old_v/gap
    f=brentq(lambda z:compare(z,gap,phi,MODE,128)['g'],max(lo,f0*.9999),
             min(hi,f0*1.0001),xtol=1e-12)
    v=f*gap
    p=compare(f,gap,phi,MODE,128)
    q=compare(f,gap,phi,MODE,64)
    meta=dict(material=root['material'],phi_ev=phi,gap_nm=gap,root_index=int(root['root_index']),
              voltage_v=v,field_v_nm=f)
    base=dict(meta,**p)
    updated=[]
    for label,gg,pp,vv in [('bias_minus',gap,phi,v*.99),('bias_plus',gap,phi,v*1.01),
                           ('gap_minus',gap*.99,phi,v),('gap_plus',gap*1.01,phi,v),
                           ('phi_minus',gap,phi-.05,v),('phi_plus',gap,phi+.05,v)]:
        updated.append(dict(meta,perturbation=label,**perturb(dict(meta),gg,pp,vv)))
    # Uniform field-profile comparison plus a denser logarithmic near-cathode
    # grid to resolve rho ~ x^(-1/2); x=0 density is intentionally undefined.
    x=np.unique(np.r_[0.,np.geomspace(1e-5,1.,41),np.linspace(0,1,101)])
    profiles={}
    for m in MODELS:
        j=np.exp(p['log_'+m])
        if m[0]=='l':
            profiles[m]=empty_profile(v,gap,j,x)
        else:
            theta=p['theta_fn'] if m=='pf' else p['theta_mg']
            profiles[m]=profile(v,gap,theta,j,x,128)
            low=profile(v,gap,theta,j,x,64)
            if (np.max(abs(profiles[m]['u']-low['u']))>1e-9 or
                profiles[m]['charge_error']>1e-9 or profiles[m]['cell_charge_error']>1e-7):
                raise RuntimeError(f'profile or charge balance failure {meta} {m}')
    rows=[]
    eta,unc=slopes(v,gap,phi)
    if np.max(unc)>1e-6:
        raise RuntimeError(f'unresolved derivative {meta}')
    for m,e,u in zip(MODELS,eta,unc):
        a=profiles[m]
        base['j_'+m+'_a_m2']=np.exp(p['log_'+m])
        base['eta_'+m]=e
        base['eta_'+m+'_numerical_change']=u
        base['dj_'+m+'_a_m2_v']=base['j_'+m+'_a_m2']*e/v
        base['fn_plot_slope_'+m+'_v']=-v*(e-2)
        base['flight_'+m+'_s']=a['flight_s']
        base['sheet_'+m+'_c_m2']=a['sheet_charge']
        base['ignored_sheet_'+m+'_c_m2']=a.get('ignored_sheet_charge',np.nan)
        base['cell_charge_error_'+m]=a['cell_charge_error']
        for k,xx in enumerate(x):
            rows.append(dict(meta,model=m,x_over_d=xx,potential_over_v=a['u'][k],
                field_v_nm=a['field'][k],speed_over_c=a['speed'][k]/c,charge_density_c_m3=a['rho'][k],
                ignored_ballistic_density_c_m3=a.get('ignored_density',np.full_like(x,np.nan))[k],
                integrated_charge_magnitude_c_m2=a['charge'][k],
                cell_charge_magnitude_c_m2=a['cell_charge'][k],cell_flight_charge_c_m2=a['cell_flight_charge'][k]))
    # Compare total-current-matched LF/PM observables separately.
    l,pm=profiles['lf'],profiles['pm']
    base['slope_relative_error_lf_pm']=base['dj_lf_a_m2_v']/base['dj_pm_a_m2_v']-1
    base['max_potential_difference_over_v']=float(np.max(abs(l['u']-pm['u'])))
    base['max_potential_difference_v']=base['max_potential_difference_over_v']*v
    base['max_potential_x_over_d']=float(x[np.argmax(abs(l['u']-pm['u']))])
    base['anode_field_error_lf_pm']=float(l['field'][-1]/pm['field'][-1]-1)
    base['flight_error_lf_pm']=l['flight_s']/pm['flight_s']-1
    base['charge_ratio_pm_pf']=pm['sheet_charge']/profiles['pf']['sheet_charge']
    base['g_numerical_change']=abs(p['g']-q['g'])
    # Point estimates with a numerical sensitivity margin; this is not a
    # physical error bound on either emission or the ideal diode model.
    for tol in TOLS:
        limit=int(100*tol)
        errors=[abs(np.expm1(p[k])) for k in ('g','log_barrier_laplace','log_vacuum_mg')]
        other=[abs(np.expm1(q[k])) for k in ('g','log_barrier_laplace','log_vacuum_mg')]
        changes=np.abs(np.array(errors)-other)
        base[f'numerically_resolved_cancellation_{limit}pct']=bool(
            errors[0]+changes[0]<=tol and errors[1]-changes[1]>tol and errors[2]-changes[2]>tol
            and p['log_barrier_laplace']*p['log_vacuum_mg']<0)
    return base,updated,rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/mv07cd'))
    a=parser.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    stats=[];sens=[];profiles=[]
    for row in read(ROOT/'experiments/mv07/roots.csv'):
        if row['mode']!=MODE: raise ValueError('unsupported archived root mode')
        s,u,p=run_case(row)
        stats.append(s);sens.extend(u);profiles.extend(p)
        print(row['material'],row['gap_nm'],'profile and sensitivity completed',flush=True)
    write(a.output/'planar-diagnostics.csv',stats)
    write(a.output/'planar-perturbations.csv',sens)
    write(a.output/'planar-profiles.csv',profiles)


if __name__=='__main__':main()
