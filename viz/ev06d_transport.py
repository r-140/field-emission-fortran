"""Stationary axisymmetric Poisson + re-traced Newton trajectories (EV-06D).

The moving source is a regularized ring ensemble sampled by time quadrature.
Use the same cathode BEM, emission laws, launch approximation and circuit as
EV-06B. This is a stationary mean-field, not time-dependent particle-in-cell.
"""
from dataclasses import dataclass
from functools import lru_cache
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import lu_factor,lu_solve
from scipy.special import ellipkm1,ellipe,roots_legendre

from ev02_field import panels,surface_matrix
from ev04 import image_profiles
from ev04_barrier import BarrierDomain
from ev04_potential import cap_profiles
from ev05 import CONTACT,R_SHANK
from ev06_planar import ACCEL
from ev06_tip import (LocalEmission,COULOMB_EV_NM,NA_FS_TO_ELECTRONS,ring_kernel,
                      surface_influence,trace)


def ring_terms(r,z,sr,sz,soft,derivative=False):
    """K(m)/sqrt(D) and its spatial gradient; weights supplied separately.

    D = (r+s)^2 + dz^2 + a^2, m = 4*r*s/D. Use signed r by
    axial symmetry, and the analytic small-r limit to avoid cancellation.
    """
    r=np.asarray(r).ravel()[:,None];z=np.asarray(z).ravel()[:,None]
    rr=abs(r);dz=z-sz
    c=(rr-sr)**2+dz**2+soft**2
    d=(rr+sr)**2+dz**2+soft**2
    root=np.sqrt(d)
    k=ellipkm1(c/d)
    value=k/root
    if not derivative:
        return value
    e=ellipe(4*rr*sr/d)
    gz=-dz*e/(c*root)
    small=rr<1e-5*root
    with np.errstate(divide='ignore',invalid='ignore'):
        gr=(e*(sr**2-rr**2+dz**2+soft**2)/c-k)/(2*rr*root)
    a=sr**2+dz**2+soft**2
    near=np.broadcast_to(rr,d.shape)
    gr[small]=(np.pi/2*near[small]*(sr**2/2-dz**2-soft**2)[small]/a[small]**2.5)
    return value,gr*np.sign(r),gz


@lru_cache(maxsize=2)
def native_evaluator(path):
    from ev06d_native import NativeRing
    return NativeRing(path)


class RingField:
    """Vvac minus the single-layer magnitude from cathode and beam.

    All sources carry an opposite image across the anode plane. The cathode
    coefficient includes the induced change due to the actual beam positions.
    """
    def __init__(self,gap,v,r,z,soft,weight):
        self.gap=gap;self.v=v
        self.r=np.asarray(r);self.z=np.asarray(z)
        self.soft=np.asarray(soft);self.weight=np.asarray(weight)
        # Explicit opt-in; default and all earlier reference rows remain SciPy.
        path=os.environ.get('EV06D_NATIVE')
        self.native=native_evaluator(path) if path else None

    def evaluate(self,r,z,derivative=False):
        if self.native is not None:
            return self.native.evaluate(self.gap,self.v,r,z,self.r,self.z,self.soft,self.weight,derivative)
        a=ring_terms(r,z,self.r,self.z,self.soft,derivative)
        b=ring_terms(r,z,self.r,2*self.gap-self.z,self.soft,derivative)
        if derivative:
            return (self.v-(a[0]-b[0])@self.weight,
                    np.column_stack((-(a[1]-b[1])@self.weight,-(a[2]-b[2])@self.weight)))
        return self.v-(a-b)@self.weight

    def drop(self,r,z):
        return self.evaluate(r,z)

    def gradient(self,r,z):
        return self.evaluate(r,z,True)[1]


@dataclass
class Trajectories:
    r:np.ndarray
    z:np.ndarray
    dt:np.ndarray
    flight:np.ndarray
    energy_error:float
    min_potential:float
    impact_r:np.ndarray


def retrace(field,starts,normals,flight_guess,segments,*,outside=None,rtol=1e-7,max_step=.12,surface_drop=None):
    """Integrate all representatives in the updated potential, until anode hit.

    Independent scaled times t_k = tau * flight_guess_k permit simultaneous
    vectorized field evaluation. After a group's first anode hit, any further
    numerical path is discarded; clamping only the field query at the anode
    prevents evaluation at fictitious image singularities beyond the plane.
    Physical times and Gauss weights are in fs.
    """
    n=len(starts);scale=np.asarray(flight_guess)
    if np.any(scale<=0) or not np.all(np.isfinite(scale)):
        raise BarrierDomain('invalid_flight_guess')
    # D(s_k) is the local vacuum-side boundary value. Each launch group
    # conserves K-D+D(s_k), not K-D when the work function is nonuniform.
    origins=np.zeros(n) if surface_drop is None else np.asarray(surface_drop,dtype=float)
    if origins.shape!=(n,) or not np.all(np.isfinite(origins)):
        raise ValueError('invalid launch surface potential')
    u=field.drop(starts[:,0],starts[:,1])-origins
    if np.any(u<=0) or not np.all(np.isfinite(u)):
        raise BarrierDomain('nonpositive_launch_energy')
    vel=np.sqrt(2*ACCEL*u)[:,None]*normals
    def rhs(t,y):
        a=y.reshape(n,4)
        g=field.gradient(a[:,0],np.minimum(a[:,1],field.gap))
        if not np.all(np.isfinite(g)):
            raise BarrierDomain('nonfinite_transport_field')
        return (np.column_stack((a[:,2:],ACCEL*g))*scale[:,None]).ravel()
    def event(k):
        def hit(t,y):
            return y.reshape(n,4)[k,1]-field.gap
        hit.direction=1
        return hit
    def last(t,y):
        return np.min(y.reshape(n,4)[:,1])-field.gap-1e-6
    last.direction=1;last.terminal=True
    sol=solve_ivp(rhs,(0.,2.5),np.column_stack((starts,vel)).ravel(),
                  method='DOP853',rtol=rtol,atol=rtol*.01,dense_output=True,
                  events=[event(k) for k in range(n)]+[last],max_step=max_step)
    if not sol.success or any(len(sol.t_events[k])==0 for k in range(n)):
        raise BarrierDomain('trajectory_no_anode_hit')
    # Gauss-Legendre residence time quadrature along the NEW trajectories.
    x,w=roots_legendre(segments)
    rp=[];zp=[];dt=[];times=[];errors=[];low=[];impacts=[]
    for k in range(n):
        end=sol.t_events[k][0]
        if end<=0:
            raise BarrierDomain('invalid_flight_time')
        t=(x+1)*end/2
        y=sol.sol(t).reshape(n,4,segments)[k]
        # Check actual integration nodes and extra dense points, not just
        # charge quadrature nodes. Cathode return invalidates the branch.
        sample=np.unique(np.r_[sol.t[sol.t<end],np.linspace(0,end,2*segments+1),t])
        yr=sol.sol(sample).reshape(n,4,len(sample))[k]
        if outside is not None and not outside(yr[0],yr[1]):
            raise BarrierDomain('trajectory_cathode_hit')
        pot=field.drop(yr[0],yr[1])-origins[k]
        kin=(yr[2]**2+yr[3]**2)/(2*ACCEL)
        if np.any(pot<=0) or not np.all(np.isfinite(pot)):
            raise BarrierDomain('nonpositive_transport_energy')
        errors.append(float(np.max(abs(kin-pot))));low.append(float(pot.min()))
        rp.extend(abs(y[0]));zp.extend(y[1])
        times.append(end*scale[k]);dt.extend(w*end*scale[k]/2)
        impacts.append(abs(sol.sol(end).reshape(n,4)[k,0]))
    return Trajectories(np.array(rp),np.array(zp),np.array(dt),
                        np.array(times),max(errors),min(low),np.array(impacts))


class MovingModel(LocalEmission):
    """New decorator. Reuse LocalEmission.local_fields without changing its laws."""
    def __init__(self,gap,n=64,groups=12,segments=16,launch=.16,soft=.12,rtol=1e-7,*,profile_samples=129,geometry=None):
        if gap<=0 or n<8 or not 1<=groups<=n or segments<2 or min(launch,soft,rtol)<=0:
            raise ValueError('Invalid geometry or trajectory resolution')
        self.gap=gap;self.n=n;self.groups=groups;self.segments=segments
        self.launch=launch;self.soft=soft;self.rtol=rtol
        # A single contour drives the BEM, barrier sampling and hit tests.
        # The default remains the original EV-02 4 nm sphere on a cone.
        geometry={} if geometry is None else geometry
        self.cap_radius=geometry.get('radius',4.)
        contour=panels(n,**geometry)
        self.rn,self.zn=contour
        self.s,self.x,self.unit,self.profiles=cap_profiles(gap,n,samples=profile_samples,contour=contour)
        s=self.s;self.images=image_profiles(s,self.x,n,gap,radius=self.cap_radius)
        self.matrix,_=surface_matrix(self.rn,self.zn,gap)
        self.lu=lu_factor(self.matrix)
        self.paths,self.membership=trace(s,n,groups,segments,launch,contour=contour)
        if self.paths.failures:
            raise BarrierDomain('empty_gap_path_failure')
        picks=[np.flatnonzero(self.membership==j)[np.sum(self.membership==j)//2] for j in range(groups)]
        self.normals=np.column_stack((s.nr[picks],s.nz[picks]))
        self.starts=np.column_stack((s.r[picks],s.z[picks]))+launch*self.normals
        self.group=np.repeat(np.arange(groups),segments)
        x=self.x[:,1:]
        self.pr=(s.r[:n,None]+s.nr[:n,None]*x).ravel()
        self.pz=(s.z[:n,None]+s.nz[:n,None]*x).ravel()
        self.influence=surface_influence(self.pr,self.pz,self.rn,self.zn,gap)
        # Reuse the exact EV-04 16-point Gauss panel quadrature for both
        # trajectory potential and gradient. Scalar coefficients update, not nodes.
        _,weights=roots_legendre(16)
        ds=np.hypot(np.diff(self.rn),np.diff(self.zn))
        self.panel_weights=(ds[:,None]*weights/2).ravel()*s.source_r/np.pi
        self.panel_index=np.repeat(np.arange(len(s.field)),len(weights))

    def outside(self,r,z):
        r=abs(r);select=(z<=0)&(z>=self.zn[3*self.n])
        boundary=np.interp(z[select],self.zn[:3*self.n+1][::-1],self.rn[:3*self.n+1][::-1])
        return np.all(r[select]>boundary) and np.all(z>=self.zn[3*self.n])

    def electrostatics(self,v,r,z,q):
        # Each q is a positive expected electron count. Negative beam charge
        # and compensating induced cathode charge solve the Dirichlet problem.
        direct=ring_kernel(self.s.r,self.s.z,r,z,self.gap,self.soft)@q
        sigma=lu_solve(self.lu,direct)
        boundary=float(np.max(abs(self.matrix@sigma-direct)))
        coeff=v*self.s.field-sigma
        field=RingField(self.gap,v,np.r_[self.s.source_r,r],np.r_[self.s.source_z,z],
                        np.r_[np.zeros(len(self.s.source_r)),np.full(len(r),self.soft)],
                        np.r_[coeff[self.panel_index]*self.panel_weights,2/np.pi*COULOMB_EV_NM*q])
        return sigma,coeff,field,boundary

    def emission(self,law,f,profile_drop):
        return self.local_fields(law,f,profile_drop)

    def launch_surface_drop(self):
        return None

    def empty_apex_field(self,v):
        return v*self.s.field[0]

    def solve(self,law,applied,delta=CONTACT,resistance=R_SHANK,limit=45,callback=None,initial_current=None,*,
              iteration_tolerance=2e-4,max_step=.12,diagnostics=None,initial_mixing=.85):
        # Independently adjustable numerical controls; defaults reproduce EV-06D.
        if not np.all(np.isfinite([iteration_tolerance,max_step])) or min(iteration_tolerance,max_step)<=0:
            raise ValueError("Invalid convergence controls")
        if not np.isfinite(initial_mixing) or not .15<=initial_mixing<=1.:
            raise ValueError('Invalid initial mixing')
        position_tolerance=.01*self.soft*iteration_tolerance/2e-4
        p=self.paths
        r=p.r.copy();z=p.z.copy();q=np.zeros(len(r));total=0.
        v=applied-delta
        if v<=0:
            return dict(status='nonpositive_vacuum_voltage',iterations=0)
        if initial_current is not None and np.isfinite(initial_current) and initial_current>0:
            # Warm-start from the preceding same-law frozen-path prediction.
            # It is a numerical seed only, never a measured-current constraint.
            total=float(initial_current)
            v=applied-delta-resistance*total*1e-9
            if v<=0:
                return dict(status='nonpositive_vacuum_voltage',iterations=0)
            try:
                group,flank,_=self.emission(law,v*self.s.field[:3*self.n],lambda:v*self.unit[:,1:])
            except BarrierDomain as ex:
                return dict(status=str(ex),iterations=0)
            q=NA_FS_TO_ELECTRONS*group[self.group]*(total/(group.sum()+flank))*p.dt/np.sqrt(v)
        flight=p.flight_fs_at_1v/np.sqrt(v)
        mixing=initial_mixing;last=np.inf
        for k in range(limit):
            v=applied-delta-resistance*total*1e-9
            if v<=0:
                return dict(status='nonpositive_vacuum_voltage',iterations=k+1)
            try:
                sigma,coeff,field,boundary=self.electrostatics(v,r,z,q)
                # Same local MG field and full curved barrier response as EV-06B.
                def profile():
                    response=self.influence@sigma-ring_kernel(self.pr,self.pz,r,z,self.gap,self.soft)@q
                    return v*self.unit[:,1:]+response.reshape(self.n,-1)
                group,flank,f=self.emission(law,coeff[:3*self.n],profile)
                emitted=group.sum()+flank
                if not np.isfinite(emitted) or emitted<=0:
                    raise BarrierDomain('invalid_emission_current')
                if flank/emitted>.005:
                    raise BarrierDomain('uncovered_transport_flux')
                # Independently check Newton energy conservation. Tighten the
                # integrator when necessary rather than accepting a failed path.
                tolerance=max(5e-5*v,1e-5)
                for attempt in range(3):
                    paths=retrace(field,self.starts,self.normals,flight,self.segments,
                                  outside=self.outside,rtol=self.rtol*0.1**attempt,max_step=max_step,
                                  surface_drop=self.launch_surface_drop())
                    if paths.energy_error<=tolerance:
                        break
                else:
                    raise BarrierDomain('trajectory_energy_residual')
                # Charge conservation per group: I_g dt/e on actual new paths.
                wanted=NA_FS_TO_ELECTRONS*group[self.group]*paths.dt
            except BarrierDomain as ex:
                return dict(status=str(ex),iterations=k+1)
            qerr=float(np.linalg.norm(wanted-q,ord=1)/max(wanted.sum(),1e-30))
            ierr=abs(emitted-total)/max(emitted,1e-30)
            # Charge residual alone would miss a migrating beam. Compare the
            # same Gauss-time nodes in old/new paths and actual flight times.
            pos=float(np.max(np.hypot(paths.r-r,paths.z-z)))
            terr=float(np.max(abs(paths.flight/flight-1)))
            # At convergence, both the source weights and source locations are
            # fixed, with independently enforced energy and Dirichlet residuals.
            err=max(qerr,ierr,terr,pos/self.soft*.02)
            if callback:
                callback(k+1,qerr,ierr,pos,terr,emitted,paths.energy_error)
            if max(qerr,ierr,terr)<iteration_tolerance and pos<position_tolerance:
                expected=float(group@paths.flight*NA_FS_TO_ELECTRONS)
                balance=abs(wanted.sum()-expected)/max(expected,1e-30)
                displacement=float(np.max(np.hypot(paths.r-p.r,paths.z-p.z)))
                apex_deficit=float(1-f[0]/self.empty_apex_field(v))
                if diagnostics is not None:
                    # Report validated final cap fields, collected represented flux,
                    # flight times and anode radii; no flank current is invented.
                    diagnostics(dict(cap_field=f[:self.n].copy(),groups=group.copy(),
                                     flight=paths.flight.copy(),impact=paths.impact_r.copy(),
                                     r=paths.r.copy(),z=paths.z.copy(),
                                     collected_na=float(group.sum())))
                return dict(status='ok',iterations=k+1,poisson_na=emitted,vacuum_v=v,
                            field_v_nm=float(f[0]),field_deficit=apex_deficit,
                            charge_electrons=float(wanted.sum()),charge_residual=qerr,
                            current_residual=ierr,position_residual_nm=pos,flight_residual=terr,
                            flux_balance=balance,energy_error_v=paths.energy_error,
                            boundary_residual_v=boundary,uncovered_fraction=flank/emitted,
                            max_path_shift_nm=displacement,flight_fs_max=float(paths.flight.max()))
            if err>last*1.1:
                mixing=max(.15,mixing*.6)
            q=(1-mixing)*q+mixing*wanted
            r=(1-mixing)*r+mixing*paths.r;z=(1-mixing)*z+mixing*paths.z
            flight=(1-mixing)*flight+mixing*paths.flight
            total=(1-mixing)*total+mixing*emitted
            if not self.outside(r,z):
                return dict(status='relaxed_source_in_cathode',iterations=k+1)
            last=err
        return dict(status='unconverged',iterations=limit)
