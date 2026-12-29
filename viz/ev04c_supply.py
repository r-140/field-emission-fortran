"""Energy-resolved cold free-electron supply, normalized to tangent MG.

The reference is numerical WKB action + Kemble transmission, not an exact
Schrodinger scattering solution for the real metal/vacuum interface.
"""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.special import roots_legendre

from ev03_reference import FN_A,FN_B,PHI,Q,angular_rule as sn_rule
from ev04_barrier import WKB, BarrierDomain, angular_rule, quadrature, reference_terms

Z_SUPPLY=FN_A*(1.5*FN_B)**2
BAND=10.  # eV, assumed free-electron supply span; not a measured W Fermi energy
TAIL_TOL=1e-6  # relative to resolved nonlinear Kemble integral


@lru_cache(maxsize=8)
def energy_rule(order):
    x,w=roots_legendre(order)
    return (x+1)/2,w/2


def reference_ratios(g0,u,w,action,tu=None,tw=None):
    # Normalize to infinite-band tangent MG. This avoids underflow at large G0.
    delta=np.maximum(action-g0,0.)
    if tu is None:
        tu,tw=u,w
    tangent=tw*tu*np.exp(-tu)
    nonlinear=w*u*np.exp(-delta)
    return np.array([tangent.sum(),(tangent/(1+np.exp(-g0-tu))).sum(),
                     nonlinear.sum(),(nonlinear/(1+np.exp(-action))).sum()])


def sn_terms(field,height,order=128):
    """Planar SN action and normalized derivative for one or many barrier heights."""
    height=np.asarray(height,dtype=float)
    f=4*Q*field/height**2
    if np.any((f<=0)|(f>=1)):
        raise BarrierDomain('planar_barrier_suppressed_or_invalid')
    sin2,cos2,w=sn_rule(order)
    d=np.sqrt(1-f)[...,None]
    u=np.sqrt((f/(2*(1+d[...,0])))[...,None]+d*sin2)
    v=3*(1-f)*np.sum((sin2*cos2/u)*w,axis=-1)
    t=np.sum(u*w,axis=-1)
    return FN_B*1e-9*height**1.5/field*v,t


def shifted_actions(barrier,base,xmax,eps,order=64):
    """Vectorized positive energy deficits shift H upwards, moving both roots.

    Reuse the two Fermi-level roots as inner brackets. No extrapolation beyond
    the profile. A missing outer root is not silently interpreted as no current.
    """
    eps=np.asarray(eps,dtype=float)
    xmin=1e-4
    if np.any(eps<=0) or not np.all(np.isfinite(eps)):
        raise BarrierDomain('invalid_energy_deficit')
    if np.any(barrier(xmin)+eps>=0) or np.any(barrier(xmax)+eps>=0):
        raise BarrierDomain('energy_turning_point_outside_profile')
    a=np.full_like(eps,xmin); b=np.full_like(eps,base.inner)
    c=np.full_like(eps,base.outer); d=np.full_like(eps,xmax)
    # Bracket both roots independently at each energy. The original positive
    # forbidden interval remains contained within the shifted one.
    for _ in range(52):
        m=(a+b)/2
        hit=barrier(m)+eps>0
        b=np.where(hit,m,b); a=np.where(hit,a,m)
        m=(c+d)/2
        hit=barrier(m)+eps>0
        c=np.where(hit,m,c); d=np.where(hit,d,m)
    inner=(a+b)/2; outer=(c+d)/2
    theta,w=angular_rule(order)
    width=outer-inner
    x=inner[:,None]+width[:,None]*np.sin(theta)**2
    h=barrier(x)+eps[:,None]
    if not np.all(np.isfinite(h)) or np.any(h<=0):
        raise BarrierDomain('invalid_shifted_barrier_quadrature')
    # Angular transform x=x1+(x2-x1) sin²(theta), WKB action in eV/nm units.
    return WKB*np.sum(np.sqrt(h)*width[:,None]*np.sin(2*theta)*w,axis=1)


@dataclass(frozen=True)
class Supply:
    g0: float
    slope: float
    u: np.ndarray
    w: np.ndarray
    action: np.ndarray
    tu: np.ndarray
    tw: np.ndarray
    band_ev: float
    limit_ev: float
    cutoff_ev: float
    tail_bound: float
    ratios: np.ndarray
    log_mg: float


def supply(g0,slope,action_fn,band=BAND,available=np.inf,order=32):
    """Integrate finite energy span with certified model-tail bound.

    available is the greatest energy deficit for which both turning points
    can be bracketed inside the sampled profile. If the rest of the finite
    band cannot be bounded tightly, reject instead of assuming zero current.
    For a single forbidden region, G is nondecreasing as the deficit increases.
    The remaining scaled exponential integral is bounded by the endpoint
    transmission times ∫u du. Kemble transmission is smaller than exponential.
    """
    if not np.isfinite(g0) or not np.isfinite(slope) or g0<0 or slope<=0 or band<=0 or available<=0:
        raise BarrierDomain('invalid_supply_domain')
    # Leave a margin to the outermost available turning point and use at most
    # 32 tangent-slope units initially; refine if the omitted tail is not small.
    limit=min(band,.98*available)
    cut=min(limit,32/slope)
    u0,w0=energy_rule(order)
    tangent_max=min(32.,slope*band)
    tu,tw=u0*tangent_max,w0*tangent_max
    while True:
        umax=slope*cut
        u=u0*umax; w=w0*umax
        action=action_fn(np.r_[u/slope,cut])
        if not np.all(np.isfinite(action)) or np.any(action<g0-1e-8) or np.any(np.diff(action)<-1e-8):
            raise BarrierDomain('nonmonotone_energy_action')
        ratio=reference_ratios(g0,u,w,action[:-1],tu,tw)
        # Absolute bound in units of infinite-band tangent MG; divide by the
        # resolved Kemble integral for a conservative relative truncation bound.
        bound=.5*max(0.,(slope*band)**2-umax**2)*np.exp(min(0.,g0-action[-1]))
        relative=bound/ratio[3] if ratio[3]>0 else np.inf
        if relative<=TAIL_TOL:
            break
        if cut>=limit*(1-1e-12):
            raise BarrierDomain('unresolved_energy_tail')
        cut=min(limit,2*cut)
    # Tangent variants cover the full assumed band up to a negligible tail
    # above u=32, independent of the nonlinear turning-point domain.
    log_mg=np.log(Z_SUPPLY)-2*np.log(slope)-g0
    return Supply(float(g0),float(slope),u,w,action[:-1],tu,tw,band,limit,cut,relative,ratio,float(log_mg))


def planar_supply(field,phi=PHI,band=BAND,order=32):
    g0,t=sn_terms(field,phi)
    slope=WKB*np.sqrt(phi)/field*t
    return supply(g0,slope,lambda e:sn_terms(field,phi+e)[0],band,order=order)


def curved_supply(field,phi,barrier,xmax,band=BAND,order=32,action_order=64):
    base=quadrature(barrier,xmax,action_order)
    g0,t,_=reference_terms(field,phi,base)
    slope=WKB*np.sqrt(phi)/field*t
    available=min(-float(barrier(xmax)),-float(barrier(1e-4)))
    return supply(g0,slope,lambda e:shifted_actions(barrier,base,xmax,e,action_order),
                  band,available,order)


def exact_sech_transmission(energy,height,width):
    """Analytic repulsive symmetric Pöschl–Teller barrier, 0<E<=V0.

    V=V0 sech²(x/a); exact scattering with plane-wave asymptotes. This smooth
    mathematical control is not a metal/vacuum potential.
    """
    lam=(WKB*width/2)**2*height
    b=np.pi/2*np.sqrt(abs(4*lam-1))
    term=np.cosh(b)**2 if lam>=.25 else np.cos(b)**2
    s=np.sinh(np.pi*WKB*width/2*np.sqrt(energy))**2
    return s/(s+term)
