"""EV-04 barrier geometry, turning points and endpoint-regularized WKB quadrature.

Distances nm, energy eV, extracting field V/nm. The Python reference uses the
same physical equations as the Fortran action integrator, not a fitted law.
"""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_legendre

from ev03_reference import FN_A, FN_B, PHI, Q

WKB = 1.5*FN_B*1e-9


def sphere_drop(x, field, radius):
    """Potential difference along the radial normal of a fixed-potential sphere."""
    return field*x/(1+x/radius)


def planar_image(x):
    return -Q/x


def sphere_image(x, radius):
    # The conductor's induced potential contributes half the pair energy.
    return -Q/(x*(1+x/(2*radius)))


def sphere_plane_image(x, mu, radius, gap, reflections=24):
    """Image self-energy for a point outside a complete grounded sphere and below a plane.

    mu = cos(polar angle). Sphere centered at the origin, plane z=R+gap.
    Two alternating image chains start with the Kelvin sphere and plane images.
    This is exact in that idealized two-boundary geometry as the series converges,
    not the Green function of a sphere-on-cone cathode.
    """
    x = np.asarray(x, dtype=float)
    r = (radius+x)*np.sqrt(max(0.,1-mu**2))
    z = (radius+x)*mu
    d = radius+gap
    if np.any(x<=0) or np.any(z>=d) or radius<=0 or gap<=0 or reflections<1 or abs(mu)>1:
        raise ValueError('Outside sphere-plane image domain')

    def sphere(q, a, b):
        distance = np.hypot(a,b)
        scale = radius**2/distance**2
        return -q*radius/distance, scale*a, scale*b

    def plane(q,a,b):
        return -q,a,2*d-b

    def term(q,a,b):
        return 2*Q*q/np.hypot(r-a,z-b)

    # Evaluate the nearest sphere image analytically to avoid cancellation at x=0.
    energy = sphere_image(x,radius)
    one = sphere(np.ones_like(x),r,z)
    two = plane(np.ones_like(x),r,z)
    energy = energy+term(*two)
    # Reflect each image only in the other boundary; alternate until both chains decay.
    for i in range(1,reflections):
        if i%2:
            one = plane(*one)
            two = sphere(*two)
        else:
            one = sphere(*one)
            two = plane(*two)
        energy = energy+term(*one)+term(*two)
    return energy


@dataclass(frozen=True)
class Quadrature:
    inner: float
    outer: float
    maximum: float
    values: np.ndarray
    weights: np.ndarray


class BarrierDomain(ValueError):
    pass


@lru_cache(maxsize=8)
def angular_rule(order):
    nodes, weights = roots_legendre(order)
    return (nodes+1)*np.pi/4, weights*np.pi/4


def quadrature(barrier, xmax, order=64, scan=97):
    """Bracket a single forbidden interval, then remove endpoint singularities.

    Reject a suppressed barrier or a missing outer turning point. Do not silently
    replace these with zero current or extrapolate a sampled potential.
    """
    x = np.geomspace(1e-4,xmax,scan)
    h = np.asarray(barrier(x),dtype=float)
    if not np.all(np.isfinite(h)) or h[0]>=0:
        raise BarrierDomain('invalid_inner_domain')
    j = int(np.argmax(h))
    if j==len(x)-1 or j==0:
        raise BarrierDomain('unresolved_maximum')
    # Refine the maximum even if coarse samples miss a thin positive barrier.
    optimum = minimize_scalar(lambda z:-float(barrier(z)),bounds=(x[j-1],x[j+1]),method='bounded',
                              options={'xatol':1e-12})
    maximum = -optimum.fun
    if not optimum.success or not np.isfinite(maximum):
        raise BarrierDomain('unresolved_maximum')
    if maximum<=0:
        raise BarrierDomain('suppressed')
    if h[-1]>=0:
        raise BarrierDomain('unresolved_outer_domain')
    # Retain exactly one connected positive region. The maximum is used even
    # when no scan sample is positive. Reject a multi-barrier profile.
    positive = np.flatnonzero(h>0)
    if len(positive) and np.any(np.diff(positive)>1):
        raise BarrierDomain('multiple_forbidden_regions')
    inner = brentq(barrier,x[0],optimum.x,xtol=1e-13)
    outer = brentq(barrier,optimum.x,x[-1],xtol=1e-13)
    theta, weight = angular_rule(order)
    # x=x1+(x2-x1) sin²(theta); dx/dtheta cancels square-root singularities.
    width = outer-inner
    nodes = inner+width*np.sin(theta)**2
    values = np.asarray(barrier(nodes))
    weights = width*np.sin(2*theta)*weight
    if not np.all(np.isfinite(values)) or np.any(values<=0):
        raise BarrierDomain('invalid_quadrature')
    return Quadrature(inner,outer,maximum,values,weights)


def reference_terms(field,phi,quad):
    """G, normalized derivative t, and ln(J/A m^-2), using angular quadrature."""
    action = WKB*np.dot(quad.weights,np.sqrt(quad.values))
    t = field*np.dot(quad.weights,1/np.sqrt(quad.values))/(2*np.sqrt(phi))
    log_j = np.log(FN_A)+2*np.log(field*1e9)-np.log(phi)-2*np.log(t)-action
    return np.array([action,t,log_j])


def isolated_barrier(field,radius,mode,phi=PHI):
    """Independent ablations at matched local F; no voltage adjustment."""
    if field<=0 or radius<=0 or phi<=0 or field*radius<=phi:
        raise BarrierDomain('no_classically_allowed_far_vacuum')
    xmax=max(4*phi/field,2*phi/(field-phi/radius))
    def barrier(x):
        x=np.asarray(x)
        drop = sphere_drop(x,field,radius) if mode in ('field','both') else field*x
        image = sphere_image(x,radius) if mode in ('image','both') else planar_image(x)
        return phi-drop+image
    return barrier,xmax
