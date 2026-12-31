"""Dense numerical check of the selected curved profiles."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq

from ev03_reference import PHI, Q
from ev04 import cap_barrier
from ev04_barrier import WKB
from ev04c_supply import BAND, Z_SUPPLY, curved_supply
from ev06_tip import ring_kernel
from mv08b import read
from mv08b_report import write
from mv08b5 import GeometryPair, GAP
from mv08b5_transport import Kernel, compile_kernel


def images(distance,radius,mu):
    # Direct signed image sum in the sphere-centered meridian. Include the
    # nearest image numerically too. Each chain alternates inversion/reflection.
    source=np.array([np.sqrt(1-mu**2),mu])[:,None]*(radius+distance)
    energy=np.zeros_like(distance)
    for first in (0,1):
        p=source.copy()
        q=np.ones_like(distance)
        for k in range(48):
            if (first+k)%2:
                p[1]=2*(radius+GAP)-p[1]
                q=-q
            else:
                scale=radius/np.linalg.norm(p,axis=0)
                p*=scale**2
                q*=-scale
            energy+=2*Q*q/np.linalg.norm(source-p,axis=0)
    return energy


def dense_terms(x,h,order):
    # Interpolate H itself on a dense log grid. Locate each shifted turning
    # pair independently, then use angular midpoints instead of Gaussian nodes.
    i=int(h.argmax())
    if not (0<i<len(x)-1 and h[i]>0 and max(h[0],h[-1])<-BAND):
        raise ValueError('supply band outside dense profile')
    curve=CubicSpline(x,h,extrapolate=False)
    t=np.linspace(0,1,order+1)
    eps=BAND*t**2
    roots=[]
    for e in eps:
        def shifted(y):
            return curve(y)+e
        roots.append((brentq(shifted,x[0],x[i]),brentq(shifted,x[i],x[-1])))
    lo,hi=np.array(roots).T
    # dx/dtheta removes the endpoint singularities in G and dG/de.
    da=np.pi/(2*order)
    a=(np.arange(order)+.5)*da
    xx=lo[:,None]+(hi-lo)[:,None]*np.sin(a)**2
    weights=(hi-lo)[:,None]*np.sin(2*a)*da
    values=curve(xx)+eps[:,None]
    if not np.all(values>0):
        raise ValueError('multiple or invalid barrier')
    actions=WKB*np.sum(weights*np.sqrt(values),axis=1)
    slope=.5*WKB*np.sum(weights[0]/np.sqrt(values[0]))
    # Tangent cold MG density and direct finite-band Kemble integral in A/m².
    mg=Z_SUPPLY*np.exp(-actions[0])/slope**2
    er=Z_SUPPLY*simpson(eps*2*BAND*t/(1+np.exp(actions)),x=t)
    return actions[0],mg,er


def check(task):
    row,lib=task
    r=float(row['radius_nm'])
    m=GeometryPair(r,float(row['aspect']))
    s=m.s
    v=float(row['voltage_v'])
    sr,sz,q=[np.array(json.loads(row[k])) for k in ('beam_r_nm','beam_z_nm','beam_electrons')]
    sigma,coeff,source,_=m.electrostatics(v,sr,sz,q)
    if not np.allclose(coeff[:m.n],json.loads(row['poisson_cap_field_profile']),rtol=1.e-9,atol=0):
        raise ValueError('beam replay mismatch')
    direct=Kernel(lib).potential(v,source.r,source.z,source.soft,source.weight)
    response=m.influence@sigma-ring_kernel(m.pr,m.pz,sr,sz,GAP,m.soft)@q
    drops=v*m.unit[:,1:]+response.reshape(m.n,-1)
    results=[]
    for j in (0,7):
        # Original B.5 interpolation, angular quadrature and energy rule.
        profile=PchipInterpolator(m.x[j],np.r_[0.,drops[j]],extrapolate=False)
        barrier=cap_barrier('both_anode',coeff[j],1.,profile,m.images[j],radius=r)
        a=curved_supply(coeff[j],PHI,barrier,m.x[j,-1])
        mg=np.exp(a.log_mg)
        er=mg*a.ratios[3]
        # Independent dense evaluation of the same regularized charged field.
        x=np.geomspace(.0001,m.x[j,-1],1025)
        h=PHI-direct(s.r[j]+s.nr[j]*x,s.z[j]+s.nz[j]*x)+images(x,r,s.nz[j])
        g1,m1,e1=dense_terms(x[::2],h[::2],128)
        g2,m2,e2=dense_terms(x,h,256)
        results.append(dict(run_id=row['run_id'],panel=j+1,action=a.g0,dense_action=g2,
            mg_a_m2=mg,dense_mg_a_m2=m2,er_a_m2=er,dense_er_a_m2=e2,
            rel_action=g2/a.g0-1,rel_mg=m2/mg-1,rel_er=e2/er-1,
            step_action=g2/g1-1,step_mg=m2/m1-1,step_er=e2/e1-1))
    return results


def barriers(base,out,workers):
    lib=compile_kernel(out)
    tasks=[(r,lib) for r in read(base/'runs.csv') if r['law']=='energy_resolved' and r['status']=='ok']
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=[r for pair in pool.map(check,tasks) for r in pair]
    write(out/'barriers.csv',rows)
