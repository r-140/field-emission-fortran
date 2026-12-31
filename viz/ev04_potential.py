"""Sample the existing EV-02 BEM potential on outward cap normals."""
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import roots_legendre

from ev02_field import kernel, panels, solve_surface


@dataclass
class Surface:
    field: np.ndarray
    area: np.ndarray
    r: np.ndarray
    z: np.ndarray
    nr: np.ndarray
    nz: np.ndarray
    gap: float
    source_r: np.ndarray
    source_z: np.ndarray
    weights: np.ndarray

    def drop(self,r,z):
        """Unit cathode-to-point potential difference, evaluated in vacuum."""
        r,z = np.broadcast_arrays(r,z)
        shape=r.shape
        r,z = r.ravel(),z.ravel()
        out = np.empty(len(r))
        for start in range(0,len(r),128):
            rr = r[start:start+128,None]
            zz = z[start:start+128,None]
            # Same axisymmetric single-layer kernel and anode image as EV-02.
            k = kernel(rr,zz-self.source_z,self.source_r)
            k -= kernel(rr,zz+self.source_z-2*self.gap,self.source_r)
            out[start:start+len(rr)] = 1-k@self.weights
        return out.reshape(shape)


def surface(r,z,gap,source_order=16):
    field,area=solve_surface(r,z,gap)
    dr,dz=np.diff(r),np.diff(z)
    ds=np.hypot(dr,dz)
    rm,zm=r[:-1]+dr/2,z[:-1]+dz/2
    # Outward normal of this pole-to-flank-to-back oriented contour.
    nr,nz=-dz/ds,dr/ds
    x,w=roots_legendre(source_order)
    node=x/2
    # Off-surface potential is nonsingular; integrate each source panel by Gauss.
    sr=(rm[:,None]+dr[:,None]*node).ravel()
    sz=(zm[:,None]+dz[:,None]*node).ravel()
    weights=(field[:,None]*ds[:,None]*w/2).ravel()
    return Surface(field,area,rm,zm,nr,nz,gap,sr,sz,weights)


def cap_profiles(gap,n,source_order=16,samples=129,*,contour=None):
    """Build reusable profile interpolants along all exposed spherical-cap normals.

    Anchor the potential to zero drop at the conductor; sample in vacuum and
    disallow extrapolation. Keep normals below the anode and within 32 nm of
    the cap. Near-field x>=0.04 nm resolves the relevant inner root;
    interpolation from x=0 is only used to bracket the classical image singularity.
    """
    s=surface(*(panels(n) if contour is None else contour),gap,source_order)
    # Never sample on or across the plane; remaining downwards rays diverge from the flank.
    plane=np.divide(gap-s.z[:n],s.nz[:n],out=np.full(n,np.inf),where=s.nz[:n]>0)
    xmax=np.minimum(32.,.9*plane)
    x=np.geomspace(.04,xmax,samples,axis=-1)
    r=s.r[:n,None]+s.nr[:n,None]*x
    z=s.z[:n,None]+s.nz[:n,None]*x
    drop=s.drop(r,z)
    x=np.column_stack((np.zeros(n),x))
    drop=np.column_stack((np.zeros(n),drop))
    if not np.isfinite(drop).all() or np.any(drop[:,1:]<=0):
        raise ValueError('Invalid off-surface potential')
    profiles=[PchipInterpolator(a,b,extrapolate=False) for a,b in zip(x,drop)]
    return s,x,drop,profiles
