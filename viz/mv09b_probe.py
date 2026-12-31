"""One-ring, empty-gap probe of the curved MG supply approximation."""
import math

from ev02_field import panels
from ev04 import cap_barrier, image_profiles
from ev04_barrier import BarrierDomain
from ev04_potential import cap_profiles
from ev04c_supply import curved_supply
from mv08b import BASE
from mv08b5 import geometry
from mv08b6 import ASPECT, MATERIALS, design


def probe(radius,field,phi,v,profile,image,xmax):
    # The uncharged BEM potential is linear in voltage. Keep the two image
    # contributions and the full nonlinear drop along the first normal.
    barrier=cap_barrier('both_anode',field,v,profile,image,phi,radius=radius)
    supply=curved_supply(field,phi,barrier,xmax,order=BASE.energy_order,
                         action_order=BASE.action_order)
    # The fourth supply ratio is finite-band nonlinear Kemble J_ER / J_MG.
    # Invert it to use the same denominator as the integrated-current error.
    ratio=float(supply.ratios[3])
    if not math.isfinite(ratio) or ratio<=0:
        raise BarrierDomain('invalid_probe_ratio')
    return 1/ratio-1


def sample_grid():
    # Compute new probes without reading any archived currents. Reuse
    # geometry only when the radius and gap match exactly.
    cache={}
    for block,r,d,m,f in design():
        if (r,d) not in cache:
            n=BASE.mesh
            contour=panels(n,**geometry(r,ASPECT))
            s,x,_,profiles=cap_profiles(d,n,samples=BASE.profile_samples,contour=contour)
            cache[r,d]=s.field[0],profiles[0],image_profiles(s,x,1,d,radius=r)[0],x[0,-1]
        normal,profile,image,xmax=cache[r,d]
        yield dict(study=block,radius_nm=r,gap_nm=d,metal=m,field_v_nm=f,
                   voltage_v=f/normal,phi_ev=MATERIALS[m],
                   estimate=probe(r,f,MATERIALS[m],f/normal,profile,image,xmax))
