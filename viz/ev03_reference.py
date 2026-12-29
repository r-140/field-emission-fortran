"""Independent Python quadrature check for the unchanged EV-02 Fortran laws.

This is an explicit verification engine, not a replacement for emitted_na.
It evaluates the same planar FN and cold MG laws with Gauss-Legendre rather
than the adaptive angular midpoint rule in murphy_good.f90.
"""
from functools import lru_cache

import numpy as np
from scipy.special import roots_legendre

PHI = 4.5  # eV, same uniform W work function as nanogap.f90
Q = 0.35999113696  # eV nm, planar image potential coefficient
FN_A = 1.541434e-6
FN_B = 6.830890e9


@lru_cache(maxsize=4)
def angular_rule(order):
    x, w = roots_legendre(order)
    angle = (x+1)*np.pi/4
    return np.sin(angle)**2, np.cos(angle)**2, w*np.pi/4


def currents(volts, unit_field, area, order=256):
    """Return nA for the same exposed panels, preserving EV-02's common mask."""
    field = volts*unit_field  # local normal extracting field in V/nm
    f = 4*Q*field/PHI**2  # scaled Schottky-Nordheim barrier field
    if np.any(f >= 1):
        return np.full(2, np.nan)
    use = field > 0
    if not np.any(use):
        return np.zeros(2)
    f, area = f[use], area[use]
    field = field[use]*1e9  # V/m for FN constants
    # FN supply prefactor and positive triangular WKB barrier exponent.
    log_supply = np.log(FN_A/PHI)+2*np.log(field)
    action = FN_B*PHI**1.5/field
    # Integrate the normalized SN action v(f) and its energy derivative t(f)
    # on the regularized angular interval [0, pi/2].
    sin2, cos2, w = angular_rule(order)
    d = np.sqrt(1-f)[:, None]
    u = np.sqrt((f/(2*(1+d[:, 0])))[:, None]+d*sin2)
    v = 3*(1-f)*np.sum((sin2*cos2/u)*w, axis=1)
    t = np.sum(u*w, axis=1)
    logs = np.array([log_supply-action, log_supply-2*np.log(t)-action*v])
    # Surface midpoint rule: J (A/m²) times ring area (nm²), converted to nA.
    return np.sum(np.exp(logs)*area, axis=1)*1e-9
