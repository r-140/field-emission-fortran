"""Planar Poisson + cold emission: exact classical transport branch."""
import numpy as np
from scipy.constants import epsilon_0, elementary_charge, electron_mass
from scipy.optimize import brentq
from scipy.special import roots_legendre

from ev03_reference import FN_A,FN_B,Q
from ev04c_supply import planar_supply,sn_terms,WKB

# Exact classical electron kinetic coefficient in nm/fs, V/nm.
ACCEL=elementary_charge/electron_mass*1e-12
CL=4/9*epsilon_0*np.sqrt(2*elementary_charge/electron_mass)


def child_langmuir(v,d_nm):
    return CL*v**1.5/(d_nm*1e-9)**2


def transport_ratio(theta):
    # Stable factorization of j(theta); j=1 at zero field, j=0 at Laplace.
    s=np.sqrt(1+3*theta)
    return 3*(1-theta)*(1+s)**2/(4*(2+s))


def log_emission(field,phi,law):
    if field<=0:
        return -np.inf
    if 4*Q*field/phi**2>=1:
        raise ValueError('suppressed_SN_barrier')
    if law=='fn':
        return np.log(FN_A/phi)+2*np.log(field*1e9)-FN_B*1e-9*phi**1.5/field
    if law=='planar_mg':
        g,t=sn_terms(field,phi)
        return np.log(FN_A/phi)+2*np.log(field*1e9)-2*np.log(t)-g
    if law=='energy_resolved':
        s=planar_supply(field,phi)
        return s.log_mg+np.log(s.ratios[3])
    raise ValueError(law)


def solve_planar(v,d_nm,phi,law,*,emission_fn=log_emission):
    field=v/d_nm
    jl=emission_fn(field,phi,law)
    jcl=child_langmuir(v,d_nm)
    # Solve for field deficit instead of theta near 1. This keeps tiny
    # weak-screening effects resolvable even when 1-theta rounds to zero.
    def resid(delta):
        return np.exp(emission_fn((1-delta)*field,phi,law)-np.log(jcl))-(
            3*delta*(1+np.sqrt(4-3*delta))**2/(4*(2+np.sqrt(4-3*delta))))
    # For very small emission use the weak-limit deficit in the floating
    # point domain where subtracting it from 1 loses precision.
    delta0=16/27*np.exp(jl-np.log(jcl))
    if delta0<1e-12:
        delta=delta0
    else:
        delta=brentq(resid,0.,1.,xtol=1e-15,rtol=1e-14)
    jp=emission_fn((1-delta)*field,phi,law)
    return dict(theta=1-delta,field_deficit=delta,log_laplace=jl,log_poisson=jp,
                jcl_a_m2=jcl,j_poisson_over_cl=np.exp(jp-np.log(jcl)),
                relative_error=np.expm1(jl-jp))


def profile_x(u,theta,order=64):
    """Dimensionless x(V) from the first integral, independently of j(theta)."""
    u=np.asarray(u,dtype=float)
    j=transport_ratio(theta)
    # x/d=integral_0^u dU/sqrt(theta²+16j/9 sqrt(U)).
    # U = t^4 removes the CL endpoint singularity.
    nodes,weights=roots_legendre(order)
    upper=np.power(u,.25)[...,None]
    t=(nodes+1)/2*upper
    den=np.sqrt(theta**2+16*j/9*t**2)
    integrand=np.divide(4*t**3,den,out=np.zeros_like(t),where=den>0)
    return np.sum(upper*weights/2*integrand,axis=-1)


def uniform_charge_fd(voltage,d_m,rho,n):
    """Independent 1D prescribed-charge finite differences on an even mesh."""
    from scipy.linalg import solve_banded
    h=d_m/n
    a=np.ones((3,n-1));a[1,:]=-2
    b=np.full(n-1,-rho/epsilon_0*h*h);b[-1]-=voltage
    return np.r_[0.,solve_banded((1,1),a,b),voltage]
