"""EV-07G stationary 3D Fourier-Poisson field with re-traced grouped beams.

The axisymmetric EV-02 conductor is unchanged. The nonuniform work-function
boundary and the regularized 3D beam density both have Fourier modes. The
cathode response is solved independently for every mode, every iteration.
This is a stationary mean-field approximation, not time-dependent PIC.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import lu_factor,lu_solve
from scipy.special import roots_legendre

from ev03 import write_csv
from ev04_barrier import BarrierDomain
from ev05 import R_SHANK
from ev05_curve import LAWS
from ev06_planar import ACCEL
from ev06_tip import COULOMB_EV_NM,NA_FS_TO_ELECTRONS,trace
from ev06d import preceding
from ev07 import contact
from ev07d import MEAN
from ev07f import FourierSurface,map_profile,emission,forward,grouped,azimuth
from ev07g_native import Native,build

CASES=('uniform','ring','single','pair')
# The EV-07F synthetic equal-area clean-W maps are reused unchanged:
# mean=4.94 eV, range 4.44..5.44 eV (Derry et al. 2015,
# doi:10.1116/1.4934685). Maps/launch parameters remain model assumptions.
LAUNCH=.16  # nm, inherited EV-06D/E/F classical launch offset
SOFT=.12    # nm, inherited Plummer source regularization

def fejer(mmax):
    """Positive normalized azimuthal source mollifier, exact DC charge."""
    return 1-np.arange(mmax+1)/(mmax+1)

def beam_sources(xyz,q,mmax,soft):
    """Each positive q is the expected electron count at one time node.

    Angular Fejer distribution centered on the *actual* source azimuth;
    m=0 is the usual uniform ring per electron, not a rescaled current.
    The modal Coulomb kernel uses the angular mean without radius factor.
    """
    xyz=np.asarray(xyz);q=np.asarray(q)
    if np.any(q<0) or not np.isfinite(q).all() or len(q)!=len(xyz):
        raise ValueError('invalid electron weights')
    r=np.hypot(xyz[:,0],xyz[:,1]);a=np.arctan2(xyz[:,1],xyz[:,0])
    amp=COULOMB_EV_NM*q[None,:]*fejer(mmax)[:,None]*np.exp(-1j*np.arange(mmax+1)[:,None]*a)
    # The origin has no defined azimuth; only the zero mode survives anyway.
    return r,xyz[:,2],np.full(len(q),soft),amp

def reconstruct(coeff,basis):
    # coeff [mode, query], basis [mode, angle] with factor 2 for m>0.
    return (coeff.T@basis).real

class Field:
    """D=Vvac - (surface + beam + opposite plane images) layer potential."""
    def __init__(self,native,gap,v,sr,sz,soft,w):
        self.native=native;self.gap=gap;self.v=v
        self.sr=sr;self.sz=sz;self.soft=soft;self.w=w
        self.modes=np.arange(len(w))
    def evaluate(self,xyz,grad=False):
        xyz=np.asarray(xyz);r=np.hypot(xyz[:,0],xyz[:,1]);z=xyz[:,2]
        a=np.arctan2(xyz[:,1],xyz[:,0]);b=np.exp(1j*a[:,None]*self.modes)
        b[:,1:]*=2
        f=self.native.evaluate(self.gap,r,z,self.sr,self.sz,self.soft,self.w,grad)
        d=self.v-np.sum(f[:,:,0]*b,axis=1).real
        if not grad:return d
        gr=-np.sum(f[:,:,1]*b,axis=1).real;gz=-np.sum(f[:,:,2]*b,axis=1).real
        gt=np.divide(-np.sum(f[:,:,0]*b*(1j*self.modes),axis=1).real,r,
                     out=np.zeros_like(r),where=r>1e-10)
        gradient=np.column_stack((gr*np.cos(a)-gt*np.sin(a),gr*np.sin(a)+gt*np.cos(a),gz))
        # Cartesian limit on axis; m=1 may produce a finite lateral field.
        mask=r<1e-10
        if np.any(mask) and len(self.modes)>1:
            h=1e-5
            for k in (0,1):
                dx=np.eye(3)[k]*h
                gradient[mask,k]=(self.evaluate(xyz[mask]+dx)-self.evaluate(xyz[mask]-dx))/(2*h)
        return d,gradient
    def drop(self,xyz):return self.evaluate(xyz)
    def gradient(self,xyz):return self.evaluate(xyz,True)[1]

@dataclass
class Paths:
    xyz:np.ndarray  # [source group, Gauss residence node, Cartesian coordinate]
    dt:np.ndarray   # fs, Gauss time weights
    flight:np.ndarray
    impact:np.ndarray
    energy_error:float

def representatives(groups,angular,case):
    """Exact symmetry of these four synthetic maps, not an axisymmetric
    assumption for the single and pair fields. Return canonical ODE groups
    and a map reconstructing every physical angular representative."""
    j=np.arange(angular)
    if case in ('uniform','ring'):
        keep=np.arange(groups)*angular
        index=np.repeat(np.arange(groups),angular)
        a=np.tile(azimuth(angular),groups)
        def rotate(x):
            v=x[index].copy();ndim=v.ndim-2
            c=np.cos(a).reshape((-1,)+(1,)*ndim);s=np.sin(a).reshape((-1,)+(1,)*ndim)
            rr=v[...,0].copy();yy=v[...,1].copy()
            v[...,0]=rr*c-yy*s;v[...,1]=rr*s+yy*c
            return v
        return keep,index,rotate
    if angular%4 or case not in ('single','pair'):
        keep=np.arange(groups*angular)
        return keep,keep,lambda x:x
    if case=='single':
        count=angular//2+1;mirror=np.minimum(j,angular-j)
        sx=np.ones(angular);sy=np.where(j<=angular//2,1,-1)
    else:
        half=angular//2;u=j%half;count=angular//4+1;mirror=np.minimum(u,half-u)
        sx=np.where((j<=angular//4)|(j>3*angular//4),1,-1)
        sy=np.where(j<=half,1,-1)
    keep=(np.arange(groups)[:,None]*angular+np.arange(count)).ravel()
    index=(np.arange(groups)[:,None]*count+mirror).ravel()
    signs=np.tile(np.column_stack((sx,sy,np.ones(angular))),(groups,1))
    def reflect(x):
        return x[index]*signs[:,:x.shape[-1]].reshape((len(index),)+(1,)*(x.ndim-2)+(x.shape[-1],))
    return keep,index,reflect

def retrace3d(field,starts,normals,origin,guess,rn,zn,segments,*,case,groups,angular,rtol=2e-6,max_step=.16):
    keep,index,restore=representatives(groups,angular,case)
    starts,normals,origin,guess=[np.asarray(x)[keep] for x in (starts,normals,origin,guess)]
    ng=len(starts)
    u=field.drop(starts)-origin
    if np.any(u<=0) or not np.isfinite(u).all():raise BarrierDomain('nonpositive_launch_energy')
    vel=np.sqrt(2*ACCEL*u)[:,None]*normals
    def rhs(t,y):
        a=y.reshape(ng,6);xyz=a[:,:3].copy();xyz[:,2]=np.minimum(xyz[:,2],field.gap)
        g=field.gradient(xyz)
        if not np.isfinite(g).all():raise BarrierDomain('nonfinite_transport_field')
        return (np.column_stack((a[:,3:],ACCEL*g))*guess[:,None]).ravel()
    def event(k):
        def hit(t,y):return y.reshape(ng,6)[k,2]-field.gap
        hit.direction=1
        return hit
    def last(t,y):return np.min(y.reshape(ng,6)[:,2])-field.gap-1e-6
    last.direction=1;last.terminal=True
    sol=solve_ivp(rhs,(0.,3.),np.column_stack((starts,vel)).ravel(),method='DOP853',
                  rtol=rtol,atol=rtol*.01,dense_output=True,
                  events=[event(k) for k in range(ng)]+[last],max_step=max_step)
    if not sol.success or any(len(sol.t_events[k])==0 for k in range(ng)):
        raise BarrierDomain('trajectory_no_anode_hit')
    end=np.array([e[0] for e in sol.t_events[:ng]])
    node,w=roots_legendre(segments)
    nodes=[];imp=[];samples=[];refs=[]
    for i,t in enumerate(end):
        # Independent Gauss residence-time nodes, not integration solver nodes.
        y=sol.sol((node+1)*t/2).reshape(ng,6,segments)[i].T
        nodes.append(y[:,:3])
        times=np.unique(np.r_[sol.t[sol.t<t],np.linspace(0,t,32),(node+1)*t/2])
        full=sol.sol(times).reshape(ng,6,-1)[i].T
        rr=np.hypot(full[:,0],full[:,1]);zz=full[:,2];sel=(zz<=0)&(zz>=zn[-1])
        if np.any(zz<zn[-1]) or np.any(rr[sel]<=np.interp(zz[sel],zn[::-1],rn[::-1])):
            raise BarrierDomain('trajectory_cathode_hit')
        samples.append(full);refs.extend([origin[i]]*len(full))
        imp.append(full[-1,:2])
    sample=np.concatenate(samples)
    potential=field.drop(sample[:,:3])-np.asarray(refs)
    energy=np.sum(sample[:,3:]**2,axis=1)/(2*ACCEL)
    if np.any(potential<=0) or not np.isfinite(potential).all():raise BarrierDomain('nonpositive_transport_energy')
    err=float(np.max(abs(potential-energy)))
    flight=end*guess
    return Paths(restore(np.array(nodes)),(flight[:,None]*w/2)[index],flight[index],
                 restore(np.array(imp)),err)

class Model:
    def __init__(self,gap,n,k,mmax,groups,angular,segments,soft,native):
        if mmax<6 or mmax>12 or angular<=mmax or k%angular or k<2*mmax+2:
            raise ValueError('need all patch modes, enough azimuth quadrature and more angular groups than beam modes')
        self.m=FourierSurface(gap,n,k,mmax);self.s=self.m.s
        self.gap=gap;self.n=n;self.k=k;self.M=mmax;self.groups=groups;self.angular=angular
        self.segments=segments;self.soft=soft;self.native=native
        self.lu=[lu_factor(a) for a in self.m.mat]
        # Native angular-mean kernel: meridional Gaussian weights carry r_s/2.
        self.sw=self.m.w*self.m.sr/2
        self.sr=self.m.sr;self.sz=self.m.sz
        # Cache the complete influence matrix for cap profiles; each iteration
        # can then multiply by updated induced surface coefficients.
        x=self.m.x[:,1:]
        self.pr=(self.s.r[:n,None]+self.s.nr[:n,None]*x).ravel()
        self.pz=(self.s.z[:n,None]+self.s.nz[:n,None]*x).ravel()
        self.influence=native.surface(gap,self.pr,self.pz,self.sr,self.sz,self.sw,16,mmax)
        # Extrapolate the nonconstant patch's vacuum-side normal derivative.
        off=np.array([.04,.08,.12]);ss=self.s
        self.nr=np.broadcast_to(ss.nr[:3*n,None],(3*n,3)).ravel()
        self.nz=np.broadcast_to(ss.nz[:3*n,None],(3*n,3)).ravel()
        self.fr=(ss.r[:3*n,None]+ss.nr[:3*n,None]*off).ravel()
        self.fz=(ss.z[:3*n,None]+ss.nz[:3*n,None]*off).ravel()
        inf=native.surface(gap,self.fr,self.fz,self.sr,self.sz,self.sw,16,mmax,(self.nr,self.nz))
        self.intercept=np.linalg.inv(np.vander(off,3,increasing=True))[0]
        self.normal=np.einsum('j,mijp->mip',self.intercept,inf.reshape(mmax+1,3*n,3,4*n))
        p,_=trace(self.s,n,groups,segments,LAUNCH)
        if len(p.flight_fs_at_1v)!=groups:raise BarrierDomain('empty_trajectory_failure')
        self.empty_flight=np.repeat(p.flight_fs_at_1v,angular)

    def surface_coeff(self,b):
        return np.array([lu_solve(self.lu[i],row) for i,row in enumerate(b)])
    def influence_drop(self,coeff):
        a=np.einsum('mqp,mp->mq',self.influence[:len(coeff)],coeff,optimize=True)
        return reconstruct(a,self.basis).reshape(self.n,-1,self.k).transpose(0,2,1)
    def configure(self,case):
        self._vacuum_cache={}
        self.case=case;self.phi,self.width=map_profile(self.s,self.n,self.k,case)
        self.mm=0 if case in ('uniform','ring') else self.M
        self.basis=self.m.basis[:self.mm+1]
        delta=np.fft.rfft(self.phi-MEAN,axis=1).T/self.k
        delta[abs(delta)<1e-13]=0.
        self.delta=delta[:self.mm+1]
        self.patch=self.surface_coeff(self.delta)
        # Patch field and local relative drop D(x)-D(s), with boundary origin.
        self.pfield=-reconstruct(np.einsum('mqp,mp->mq',self.normal[:self.mm+1],self.patch),self.basis)
        self.pprofile=-self.influence_drop(self.patch)+self.phi[:self.n,:,None]-MEAN
        self.starts,self.normals,self.origin,_,_,_=grouped(self.m,self.phi,np.zeros((3*self.n,self.k)),
                                                          self.groups,self.angular)

    def group_flux(self,current):
        return grouped(self.m,self.phi,current,self.groups,self.angular)[3]
    def make_field(self,v,induced=None,beam=None):
        coeff=self.patch.copy()
        coeff[0]+=v*self.s.field
        if induced is not None:coeff-=induced
        surface=np.repeat(coeff,16,axis=1)*self.sw
        if beam is None:return Field(self.native,self.gap,v,self.sr,self.sz,np.zeros_like(self.sr),surface)
        r,z,soft,w=beam
        return Field(self.native,self.gap,v,np.r_[self.sr,r],np.r_[self.sz,z],
                     np.r_[np.zeros_like(self.sr),soft],np.concatenate((surface,w),axis=1))

    def beam(self,xyz,q):
        # Collapse duplicated azimuths only in the mathematically axisymmetric
        # m=0 limit. All physical angular representatives remain in flux data.
        r,z,soft,w=beam_sources(xyz,q,self.mm,self.soft)
        # Exact symmetry copies have the same r,z. Sum their complex Fourier
        # weights BEFORE evaluating kernels; do not throw away any charge or
        # non-axisymmetric mode. This also collapses axisymmetric rings.
        keep,index,_=representatives(self.groups,self.angular,self.case)
        node=(keep[:,None]*self.segments+np.arange(self.segments)).ravel()
        dest=(index[:,None]*self.segments+np.arange(self.segments)).ravel()
        summed=np.zeros((self.mm+1,len(node)),dtype=complex)
        for i in range(len(summed)):np.add.at(summed[i],dest,w[i])
        return r[node],z[node],soft[node],summed
    def direct(self,r,z,b,grad=False):
        return self.native.evaluate(self.gap,r,z,*b,grad)
    def state(self,v,xyz,q,law,*,physical_normal=False):
        beam=self.beam(xyz,q)
        d=self.direct(self.s.r,self.s.z,beam)[:,:,0].T
        induced=self.surface_coeff(d)
        # D_beam = +induced single layer - direct electron charge magnitude.
        # Dirichlet condition is homogeneous for all beam modes.
        boundary=float(np.max(abs(self.m.mat[:self.mm+1]@induced[...,None]-d[...,None])))
        field=self.make_field(v,induced,beam)
        # Inherited EV-06D homogeneous-boundary normal field approximation:
        # induced surface coefficient subtracts from extracting field. Exact
        # for exterior sources and ideal conductors; compare direct vacuum
        # derivative separately since finite Plummer tails enter the metal.
        charge_field=-reconstruct(induced,self.basis)[:3*self.n]
        if physical_normal:
            charge_field=self.vacuum_normal(induced,beam)
        if law=='planar_mg':profile=self.pprofile
        else:
            direct=self.direct(self.pr,self.pz,beam)[:,:,0].T
            direct=reconstruct(direct,self.basis).reshape(self.n,-1,self.k).transpose(0,2,1)
            profile=self.pprofile+self.influence_drop(induced)-direct
        return field,self.pfield+charge_field,profile,boundary,induced,beam

    def vacuum_normal(self,induced,beam):
        d=self.direct(self.fr,self.fz,beam,True)
        d=d[:,:,1]*self.nr[:,None]+d[:,:,2]*self.nz[:,None]
        dn=np.einsum('j,ijm->mi',self.intercept,d.reshape(3*self.n,3,self.mm+1))
        actual=np.einsum('mqp,mp->mq',self.normal[:self.mm+1],induced)-dn
        return reconstruct(actual,self.basis)

    def trace(self,field,guess,max_step):
        for rtol in (2e-6,2e-7,2e-8):
            p=retrace3d(field,self.starts,self.normals,self.origin,guess,
                        self.m.rn[:3*self.n+1],self.m.zn[:3*self.n+1],self.segments,
                        case=self.case,groups=self.groups,angular=self.angular,rtol=rtol,max_step=max_step)
            if p.energy_error<=max(5e-5*field.v,1e-5):return p
        raise BarrierDomain('trajectory_energy_residual')

    def solve(self,law,terminal,*,fixed=False,tol=2e-4,limit=30,max_step=.16,
              physical_normal=False,source_scale=1.,verbose=False,seed=None):
        # Real forward circuit branch, no normalization to measured 10 nA.
        key=(law,terminal,max_step)
        if key not in self._vacuum_cache:
            v,cur,_=forward(self.m,law,terminal,self.phi,self.pfield,self.pprofile)
            initial=self.make_field(v)
            empty=self.trace(initial,self.empty_flight/np.sqrt(v),max_step)
            self._vacuum_cache[key]=(v,cur,empty)
        v,cur,empty=self._vacuum_cache[key]
        total=float(cur.sum());vacuum_current=total
        initial=self.make_field(v)
        flux=self.group_flux(cur)
        laplace_flux=flux.copy()
        q=flux[:,None]*empty.dt*NA_FS_TO_ELECTRONS*source_scale
        xyz=empty.xyz.copy();flight=empty.flight.copy()
        if seed is not None and not fixed:
            # Warm-start from independently converged frozen-path solution.
            # The moving fixed-point residuals still test all coordinates,
            # time weights, charge and current; no path is fixed in this solve.
            sr,sp,sf=seed
            total=sr['poisson_na'];xyz=sp.xyz.copy();flight=sp.flight.copy()
            q=sf[:,None]*sp.dt*NA_FS_TO_ELECTRONS*source_scale
        launch=self.origin[:,None]
        empty_energy=(initial.drop(empty.xyz.reshape(-1,3)).reshape(q.shape)-launch)
        mixing=.85
        history=[]
        for it in range(1,limit+1):
            v=terminal-contact(MEAN,'coupled')-R_SHANK*total*1e-9
            if v<=0:raise BarrierDomain('nonpositive_vacuum_voltage')
            field,f,profile,boundary,induced,beam=self.state(v,xyz.reshape(-1,3),q.ravel(),law,physical_normal=physical_normal)
            current=emission(self.m,law,v,self.phi,f,profile)
            emitted=float(current.sum())
            if not np.isfinite(emitted) or emitted<=0:raise BarrierDomain('invalid_emission_current')
            flux=self.group_flux(current)
            uncovered=float(current[self.n:].sum()/emitted)
            if uncovered>.005:raise BarrierDomain('uncovered_transport_flux')
            if fixed:
                # EV-06B-style fixed vacuum path lengths with actual charged
                # potential energy; no claim that these are Newton paths.
                new_energy=field.drop(empty.xyz.reshape(-1,3)).reshape(q.shape)-launch
                if np.any(new_energy<=0):raise BarrierDomain('nonpositive_transport_energy')
                dt=empty.dt*np.sqrt(empty_energy/new_energy)
                p=Paths(empty.xyz,dt,dt.sum(axis=1),empty.impact,np.nan)
            else:
                p=self.trace(field,flight,max_step)
            wanted=flux[:,None]*p.dt*NA_FS_TO_ELECTRONS*source_scale
            # Verify residence charge and stationarity of positions, not just I.
            qe=float(np.sum(abs(wanted-q))/max(wanted.sum(),1e-30))
            ie=abs(emitted-total)/emitted
            pos=float(np.linalg.norm(p.xyz-xyz,axis=-1).max())
            te=float(np.max(abs(p.flight/flight-1)))
            history.append((it,emitted,qe,ie,pos,te,boundary,p.energy_error))
            if verbose:print('iteration',self.gap,self.case,law,it,f'{emitted:.5g}',f'q={qe:.3g}',f'pos={pos:.3g}',flush=True)
            if max(qe,ie,te)<tol and pos<.01*self.soft*tol/2e-4:
                expect=float((flux@p.flight)*NA_FS_TO_ELECTRONS*source_scale)
                balance=abs(wanted.sum()-expect)/max(expect,1e-30)
                normdiff=float(np.max(abs(self.vacuum_normal(induced,beam)+reconstruct(induced,self.basis)[:3*self.n]))) if source_scale else 0.
                final=dict(status='ok',iterations=it,poisson_na=emitted,vacuum_na=vacuum_current,
                           vacuum_v=v,charge_electrons=float(wanted.sum()),charge_residual=qe,
                           current_residual=ie,position_residual_nm=pos,flight_residual=te,
                           flux_balance=balance,boundary_residual_v=boundary,energy_error_v=p.energy_error,
                           uncovered_fraction=uncovered,normal_approx_difference_v_nm=normdiff,
                           max_path_shift_nm=float(np.linalg.norm(p.xyz-empty.xyz,axis=-1).max()),
                           max_normal_deficit_v_nm=float(np.max(-f+self.pfield)),
                           circuit_residual_v=abs(v+contact(MEAN,'coupled')+emitted*R_SHANK*1e-9-terminal))
                return final,p,empty,flux,laplace_flux,history,field
            xyz=(1-mixing)*xyz+mixing*p.xyz
            q=(1-mixing)*q+mixing*wanted
            flight=(1-mixing)*flight+mixing*p.flight
            total=(1-mixing)*total+mixing*emitted
        raise BarrierDomain('self_consistency_not_converged')

def metrics(p,empty,flux,old_flux,angular,source_scale):
    def footprint(impact,q):
        w=q/q.sum();c=w@impact;cov=(impact-c).T@(w[:,None]*(impact-c))
        e=np.linalg.eigvalsh(cov)
        return c,float(np.sqrt(e[-1]/e[0]))
    c,ratio=footprint(p.impact,flux)
    old,old_ratio=footprint(empty.impact,old_flux)
    reweighted,_=footprint(empty.impact,flux)
    w=flux/flux.sum()
    angles=np.tile(azimuth(angular),len(flux)//angular)
    qq=flux[:,None]*p.dt*NA_FS_TO_ELECTRONS*source_scale
    a=np.arctan2(p.xyz[:,:,1],p.xyz[:,:,0])
    def moment(q,order):return float(abs(q@np.exp(1j*order*angles))/q.sum())
    # Optical effects: emission redistribution versus trajectory deflection.
    return dict(centroid_x_nm=c[0],centroid_y_nm=c[1],
                vacuum_centroid_x_nm=old[0],vacuum_centroid_y_nm=old[1],
                reweighted_centroid_x_nm=reweighted[0],reweighted_centroid_y_nm=reweighted[1],
                centroid_total_shift_nm=float(np.linalg.norm(c-old)),
                centroid_reweight_shift_nm=float(np.linalg.norm(reweighted-old)),
                centroid_path_shift_nm=float(np.linalg.norm(c-reweighted)),
                impact_rms_shift_nm=float(np.sqrt(w@np.sum((p.impact-empty.impact)**2,axis=1))),
                footprint_axis_ratio=ratio,vacuum_axis_ratio=old_ratio,
                flux_m1=moment(flux,1),vacuum_flux_m1=moment(old_flux,1),
                flux_m2=moment(flux,2),vacuum_flux_m2=moment(old_flux,2),
                source_center_m1=float(abs(np.sum(qq*np.exp(-1j*a)))/max(qq.sum(),1e-30)),
                source_center_m2=float(abs(np.sum(qq*np.exp(-2j*a)))/max(qq.sum(),1e-30)))

@lru_cache(maxsize=2)
def get_model(gap,n,k,mmax,groups,angular,segments,soft,native_path):
    return Model(gap,n,k,mmax,groups,angular,segments,soft,Native(native_path))

def job(args):
    gap,case,n,k,mmax,groups,angular,segments,soft,tol,max_step,laws,native_path,compare_fixed,axis_check,physical_normal,zero=args
    m=get_model(gap,n,k,mmax,groups,angular,segments,soft,native_path)
    m.configure(case)
    old=None
    if axis_check and case in ('uniform','ring'):
        import os
        from ev07e import LocalizedMoving
        from ev06d_native import build as ringbuild
        # The old solver is independent, with its native ring backend.
        path=Path(native_path).with_name(f'old-ring-{gap}-{case}-{os.getpid()}.so')
        os.environ['EV06D_NATIVE']=str(path if path.exists() else ringbuild(path))
        old=LocalizedMoving(gap,n,groups,segments,LAUNCH,soft)
        old.configure_case('uniform' if case=='uniform' else 'equal30')
    previous=preceding()
    rows=[];hist=[];points=[];nodes=[]
    for law in laws:
        terminal=float(previous[gap,64,10,law]['terminal_v'])
        methods=['fixed','moving'] if compare_fixed else ['moving']
        seed=None
        for method in methods:
            meta=dict(gap_nm=gap,case=case,law=law,method=method,mesh=n,azimuth=k,
                      modes=mmax,groups=groups,angular_groups=angular,segments=segments,
                      soft_nm=soft,source_scale=0. if zero else 1.,physical_normal=physical_normal,
                      terminal_v=terminal,tolerance=tol,max_step=max_step)
            result=dict(**meta,status='not_run')
            try:
                r,p,e,f,ff,h,field=m.solve(law,terminal,fixed=method=='fixed',tol=tol,
                                          max_step=max_step,physical_normal=physical_normal,source_scale=meta['source_scale'],seed=seed)
                if method=='fixed':seed=(r,p,f)
                result.update(r);result.update(metrics(p,e,f,ff,angular,meta['source_scale']))
                result['anode_residual_v']=float(np.max(abs(field.drop(np.array([[0.,0.,gap],[1.,2.,gap],[5.,7.,gap]]))-field.v)))
                result['old_axis_na']=np.nan;result['old_axis_rel_error']=np.nan
                if old is not None and method=='moving' and not zero:
                    prior=old.solve(law,terminal,delta=contact(MEAN,'coupled'),
                                    initial_current=r['poisson_na'],iteration_tolerance=tol,max_step=max_step)
                    result['old_axis_status']=prior['status']
                    if prior['status']=='ok':
                        result['old_axis_na']=prior['poisson_na']
                        result['old_axis_rel_error']=r['poisson_na']/prior['poisson_na']-1
                hist.extend(dict(**meta,iteration=a,current_na=b,charge_residual=c,current_residual=d,
                                 position_residual_nm=e0,flight_residual=f0,boundary_residual_v=g,energy_error_v=h0)
                            for a,b,c,d,e0,f0,g,h0 in h)
                if law=='energy_resolved' and method=='moving':
                    for j in range(len(f)):
                        points.append(dict(**meta,group=j//angular,sector=j%angular,flux_na=f[j],
                                           vacuum_flux_na=ff[j],x_nm=p.impact[j,0],y_nm=p.impact[j,1],
                                           vacuum_x_nm=e.impact[j,0],vacuum_y_nm=e.impact[j,1],flight_fs=p.flight[j]))
                        for l in range(segments):
                            nodes.append(dict(**meta,group=j//angular,sector=j%angular,node=l,
                                              x_nm=p.xyz[j,l,0],y_nm=p.xyz[j,l,1],z_nm=p.xyz[j,l,2],
                                              dt_fs=p.dt[j,l],electrons=f[j]*p.dt[j,l]*NA_FS_TO_ELECTRONS*meta['source_scale']))
            except BarrierDomain as ex:result['status']=str(ex)
            rows.append(result)
            print('EV-07G',gap,case,law,method,result['status'],f"{result.get('poisson_na',np.nan):.7g}",f"iter={result.get('iterations',0)}",flush=True)
    return rows,hist,points,nodes

def plot(rows,points,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    gaps=sorted({r['gap_nm'] for r in rows})
    fig,ax=plt.subplots(1,len(gaps),figsize=(5*len(gaps),4),squeeze=False,layout='constrained')
    for a,g in zip(ax[0],gaps):
        data=[next((r for r in rows if r['gap_nm']==g and r['case']==c and r['law']=='energy_resolved'
                    and r['method']=='moving' and r['status']=='ok'),{}) for c in CASES]
        for j,key in enumerate(('vacuum_na','poisson_na')):
            a.bar(np.arange(4)+(j-.5)*.35,[r.get(key,np.nan)/1000 for r in data],.35,label=('Laplace' if j==0 else 'Poisson'))
        a.set_xticks(np.arange(4),CASES);a.set(title=f'Gap {g} nm',ylabel='Forward current (µA)')
        a.set_ylim(0,1.15*a.get_ylim()[1]);a.legend(frameon=False);a.grid(axis='y',alpha=.2)
    fig.suptitle('EV-07G · energy-resolved · same circuit and surface maps')
    fig.savefig(out/'currents.png',dpi=150);plt.close(fig)
    if not points:return
    fig,ax=plt.subplots(len(gaps),4,figsize=(12,3*len(gaps)),squeeze=False,layout='constrained')
    for axes,g in zip(ax,gaps):
        for a,c in zip(axes,CASES):
            p=[r for r in points if r['gap_nm']==g and r['case']==c]
            if not p:continue
            q=np.array([r['flux_na'] for r in p]);old=np.array([r['vacuum_flux_na'] for r in p])
            a.scatter([r['vacuum_x_nm'] for r in p],[r['vacuum_y_nm'] for r in p],
                      s=8+240*old/max(old),facecolors='none',edgecolors='#65768b',lw=.8,label='Laplace')
            a.scatter([r['x_nm'] for r in p],[r['y_nm'] for r in p],
                      s=8+240*q/max(q),c=q/max(q),cmap='viridis',vmin=0,vmax=1,alpha=.72,label='Poisson')
            a.axhline(0,color='.8',lw=.6);a.axvline(0,color='.8',lw=.6)
            a.set(title=f'{g} nm · {c}',xlabel='x (nm)',ylabel='y (nm)',aspect='equal')
        lim=max(max(abs(t) for t in (a.get_xlim()+a.get_ylim())) for a in axes)
        for a in axes:a.set(xlim=(-lim,lim),ylim=(-lim,lim))
    labelled=next((a for a in ax.flat if a.get_legend_handles_labels()[0]),None)
    if labelled is not None:labelled.legend(frameon=False,fontsize=7)
    fig.suptitle('EV-07G · grouped impact points (relative within-map flux)')
    fig.savefig(out/'impacts.png',dpi=150);plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gaps',type=int,nargs='+',choices=(5,80),default=[5,80])
    p.add_argument('--cases',nargs='+',choices=CASES,default=list(CASES))
    p.add_argument('--laws',nargs='+',choices=LAWS,default=list(LAWS))
    p.add_argument('--mesh',type=int,default=32)
    p.add_argument('--azimuth',type=int,default=24)
    p.add_argument('--modes',type=int,default=6)
    p.add_argument('--groups',type=int,default=4)
    p.add_argument('--angular-groups',type=int,default=12)
    p.add_argument('--segments',type=int,default=12)
    p.add_argument('--soft',type=float,default=SOFT)
    p.add_argument('--tolerance',type=float,default=2e-4)
    p.add_argument('--max-step',type=float,default=.16)
    p.add_argument('--compare-fixed',action='store_true')
    p.add_argument('--axis-check',action='store_true')
    p.add_argument('--physical-normal',action='store_true')
    p.add_argument('--zero-beam',action='store_true')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--split-laws',action='store_true',help='checkpoint each law independently')
    p.add_argument('--output',type=Path,default=Path('build/ev07g'))
    a=p.parse_args()
    if (a.mesh<24 or a.groups<2 or a.groups>a.mesh or a.segments<6 or a.workers<1
        or not 6<=a.modes<=12 or a.angular_groups<=a.modes or a.angular_groups%4
        or a.azimuth%a.angular_groups or a.azimuth<2*a.modes+2 or min(a.soft,a.tolerance,a.max_step)<=0):
        p.error('invalid numerical controls')
    a.output.mkdir(parents=True,exist_ok=True)
    path=build(a.output/'poisson-fourier.so')
    laws=list(dict.fromkeys(a.laws))
    batches=[[law] for law in laws] if a.split_laws else [laws]
    jobs=[(g,c,a.mesh,a.azimuth,a.modes,a.groups,a.angular_groups,a.segments,a.soft,a.tolerance,a.max_step,
           batch,str(path),a.compare_fixed,a.axis_check,a.physical_normal,a.zero_beam)
          for g in sorted(set(a.gaps)) for c in dict.fromkeys(a.cases) for batch in batches]
    rows=[];hist=[];points=[];nodes=[]
    def save(name,data):
        if not data:return
        keys=list(dict.fromkeys(k for r in data for k in r))
        write_csv(a.output/name,[{k:r.get(k,np.nan) for k in keys} for r in data])
    def record(data):
        x,y,z,w=data;rows.extend(x);hist.extend(y);points.extend(z);nodes.extend(w)
        rows.sort(key=lambda r:(r['gap_nm'],CASES.index(r['case']),LAWS.index(r['law']),r['method']))
        save('scan.csv',rows);save('history.csv',hist);save('impacts.csv',points);save('sources.csv',nodes)
    if a.workers==1:
        for j in jobs:record(job(j))
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for task in as_completed([pool.submit(job,j) for j in jobs]):record(task.result())
    plot(rows,points,a.output)
if __name__=='__main__':main()
