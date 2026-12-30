"""Stationary relativistic cold planar Poisson branch for the MV-07 extension.

This is ideal electrostatic, longitudinal, zero-injection-energy transport,
not a high-voltage device or experimentally calibrated emission model.
"""
from functools import lru_cache

import numpy as np
from scipy.constants import c, electron_mass, elementary_charge, epsilon_0
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre

from ev06_planar import log_emission

REST_V = electron_mass*c*c/elementary_charge  # electron rest energy / e [V]


def momentum(voltage):
    """Relativistic p(V) [kg m/s] for an electron emitted at rest."""
    a=np.asarray(voltage)/REST_V
    return electron_mass*c*np.sqrt(a*(2+a))


@lru_cache(maxsize=8)
def rule(order):
    x,w=roots_legendre(order)
    t=(x+1)/2
    # U = t**4 removes the zero injection velocity and CL singularities.
    return t,t**4,2*w*t**3


def poisson_coefficient(current,field,voltage):
    # First integral: F(U)^2 = Fc^2 + 2 J p(V U)/(eps0 e).
    # F_L is V/d in V/nm; convert to SI before dividing by F_L^2.
    return 2*current*momentum(voltage)/(epsilon_0*elementary_charge*(field*1e9)**2)


def shape(voltage,u):
    a=voltage/REST_V
    return np.sqrt(u*(2+a*u)/(2+a))


def width_residual(delta,s,voltage,order=64):
    """Integral dx/d minus 1, in cancellation-resistant form."""
    _,u,w=rule(order)
    # Write 1/sqrt(D)-1 using D-1 to resolve weak space charge.
    dm1=-delta*(2-delta)+s*shape(voltage,u)
    # Direct D avoids losing significance at theta near zero.
    d=(1-delta)**2+s*shape(voltage,u)
    root=np.sqrt(d)
    return float(np.sum(-w*dm1/(root*(1+root))))


def cl_current(voltage,d_nm,order=64):
    """Space-charge-limited relativistic current density [A/m²]."""
    _,u,w=rule(order)
    # theta=0: sqrt(S_CL) = integral h(U)^(-1/2) dU.
    scl=float(np.sum(w/np.sqrt(shape(voltage,u))))**2
    return scl*epsilon_0*elementary_charge*(voltage/d_nm*1e9)**2/(2*momentum(voltage))


def solve_relativistic(voltage,d_nm,phi,law,order=64):
    if not np.all(np.isfinite([voltage,d_nm,phi])) or min(voltage,d_nm,phi)<=0:
        raise ValueError('invalid diode inputs')
    field=voltage/d_nm
    jl=log_emission(field,phi,law)
    s0=poisson_coefficient(np.exp(jl),field,voltage)
    _,u,w=rule(order)
    # Leading weak-charge field deficit from linearizing the width integral.
    guess=.5*s0*float(np.sum(w*shape(voltage,u)))
    if guess<1e-12:
        delta=guess
    else:
        def resid(delta):
            if delta==1:
                return 1.  # zero cathode field gives zero emission, no branch
            logj=log_emission((1-delta)*field,phi,law)
            return width_residual(delta,poisson_coefficient(np.exp(logj),field,voltage),voltage,order)
        delta=brentq(resid,0.,1.,xtol=1e-15,rtol=1e-14)
    jp=log_emission((1-delta)*field,phi,law)
    s=poisson_coefficient(np.exp(jp),field,voltage)
    return dict(theta=1-delta,field_deficit=delta,log_laplace=jl,log_poisson=jp,
                relative_error=np.expm1(jl-jp),s=s,width_residual=width_residual(delta,s,voltage,order),
                jcl_a_m2=cl_current(voltage,d_nm,order))


def conservation(voltage,d_nm,theta,current):
    """Adaptive quadrature independent of the Gauss-Legendre fixed point."""
    field=voltage/d_nm
    s=poisson_coefficient(current,field,voltage)
    a=voltage/REST_V
    def denom(t):
        return np.sqrt(theta*theta+s*shape(voltage,t**4))
    # Integral of dx/d, and flight time integral dx/v with relativistic
    # v/c = sqrt(a U (2+a U))/(1+a U). Factor t^2 analytically at U=t^4.
    width=quad(lambda t:4*t**3/denom(t),0,1,epsabs=1e-12,epsrel=1e-12)[0]
    flight=d_nm*1e-9/c*quad(lambda t:4*t*(1+a*t**4)/
        (np.sqrt(a*(2+a*t**4))*denom(t)),0,1,epsabs=1e-12,epsrel=1e-12)[0]
    # Gauss sheet charge C/m², using rationalized difference of fields.
    sheet=epsilon_0*field*1e9*s/(np.sqrt(theta*theta+s)+theta)
    return width-1, current*flight/sheet-1, flight, sheet
