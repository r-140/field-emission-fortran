"""EV-07F: three-dimensional vacuum patch fields on the EV-02 conductor.

Fourier boundary elements retain the full meridional conductor and all azimuthal
modes of the synthetic maps. This stage is Laplace + circuit + ballistic
transport; previous EV-07E Poisson controls are kept separate.
"""
import argparse
import math
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.special import ellipkm1, ellipe, hyp2f1, roots_legendre, poch

from ev02_field import panels, kernel, surface_matrix
from ev03 import write_csv
from ev03_reference import FN_A, Q
from ev04 import cap_barrier, image_profiles
from ev04_barrier import BarrierDomain, quadrature, reference_terms
from ev04_potential import cap_profiles
from ev04c_supply import curved_supply, sn_terms
from ev05 import R_SHANK
from ev05_curve import LAWS
from ev06_planar import ACCEL
from ev06d import preceding
from ev06d_transport import RingField
from ev07 import contact
from ev07d import MEAN, LOW, HIGH
from ev07e import work_map as axis_map, CAP_LENGTH, lobe_area, resolved_case

# Synthetic comparison around the EV-07D/E representative W work functions:
# mean=4.94 eV, endpoints 4.44 and 5.44 eV (Derry et al. 2015,
# doi:10.1116/1.4934685). Contrast and patch widths are not measured.
CONTRAST=.50
CENTER=3.
POWER=3
CASES=('uniform','ring','single','pair','single_rotated','half_single','sum_pair')
MODES=2*POWER

def azimuth(k):
    return 2*np.pi*np.arange(k)/k

def map_profile(s,n,k,case,width=None):
    """Finite Fourier maps with equal cap mean, peak depression and A_phi.

    Azimuth factors are polynomials in the unit sphere's x,y components,
    hence regular at the pole. Compensation is axisymmetric and tapered.
    """
    ph=np.full((4*n,k),MEAN)
    if case=='uniform':return ph,0.
    if case=='ring':
        ph[:]=axis_map(s,n,'equal30')[:,None]
        return ph,resolved_case(s,n,'equal30').width_nm
    if case in ('half_single','sum_pair'):
        one,width=map_profile(s,n,k,'single')
        # Two half-amplitude opposite maps. The single-layer field adds
        # linearly; emission need not. Not part of the equal-peak/area set.
        if case=='half_single':return MEAN+(one-MEAN)/2,width
        return (one+np.roll(one,k//2,axis=1))/2,width
    if case not in CASES:raise ValueError(case)
    a=azimuth(k);u=(np.arange(n)+.5)/n;theta=u*3*np.pi/4
    taper=(1-u*u)**2
    arc=CAP_LENGTH*u
    mult=2 if case=='pair' else 1
    phase=np.pi/2 if case=='single_rotated' else 0.
    # (1+x)^3, or (1+x²-y²)^3; maxima at the chosen directions.
    angle=(1+np.sin(theta[:,None])**mult*np.cos(mult*(a-phase)))**POWER
    area=s.area[:n,None]/k
    target=lobe_area(s,n,axis_map(s,n,'equal30'),resolved_case(s,n,'equal30'))
    def profile(w):
        sig=w/(2*np.sqrt(2*np.log(2.)))
        bump=(np.exp(-.5*((arc-CENTER)/sig)**2)+np.exp(-.5*((arc+CENTER)/sig)**2))[:,None]*angle
        mean=np.sum(bump*area*taper[:,None])/np.sum(s.area[:n]*taper)
        shape=taper[:,None]*(bump-mean);shape/=shape.max()
        return MEAN-CONTRAST*shape
    def objective(w):
        return float(np.sum(area*np.maximum(MEAN-profile(w),0))/CONTRAST-target)
    if width is None:
        # Find the first positive root; a very broad polynomial need not
        # maintain monotonically increasing depression area.
        w=np.geomspace(.20,12.,81)
        crossing=[(a,b) for a,b in zip(w[:-1],w[1:]) if objective(a)*objective(b)<=0]
        if not crossing:raise ValueError(f'no area-match bracket: {case}, range {objective(.2):.4g} .. {objective(12.):.4g}')
        width=brentq(objective,*crossing[0],xtol=1e-10)
    ph[:n]=profile(width)
    if ph.min()<LOW-1e-10 or ph.max()>HIGH+1e-10:raise ValueError('map outside sensitivity endpoints')
    return ph,width

def harmonics(r,dz,s,mmax):
    """Yield real Fourier kernels including source radius/(4 pi).

    1/sqrt(A-B cos(a)) = (1-2q cos(a)+q²)^(-1/2)/L,
    L=(sqrt(A+B)+sqrt(A-B))/2, q=r*s/L². Its m-th Fourier coefficient
    is q^m (1/2)_m/m! 2F1(1/2,m+1/2;m+1;q²)/L.
    Use elliptic identity and stable short recurrence near q=1; direct
    hypergeometric expression away from it avoids cancellation.
    """
    r,dz,s=np.broadcast_arrays(r,dz,s)
    hp=np.hypot(r+s,dz);hm=np.hypot(r-s,dz);L=(hp+hm)/2
    q=r*s/L**2
    c0=kernel(r,dz,s)
    yield c0
    if not mmax:return
    near=q>.45;far=~near
    A=r*r+s*s+dz*dz;B=2*r*s
    # m=1 follows from the mean of sqrt(A-B cos(a)).
    chi=np.zeros_like(q);np.divide(A,B,out=chi,where=near)
    prev=c0[near]
    c1=(A[near]*prev-s[near]*hp[near]*ellipe(1-(hm[near]/hp[near])**2)/np.pi)/B[near]
    cur=c1
    qf=q[far];Lf=L[far];sf=s[far]
    for m in range(1,mmax+1):
        a=np.empty_like(q)
        a[near]=cur
        # Individually evaluated far coefficients are stable even on the axis.
        a[far]=sf/2/Lf*qf**m*(poch(.5,m)/math.factorial(m))*hyp2f1(.5,m+.5,m+1,qf*qf)
        yield a
        if m<mmax:prev,cur=cur,(2*m*chi[near]*cur-(m-.5)*prev)/(m+.5)

def matrices(rn,zn,gap,mmax):
    """All modes share the EV-02 logarithmic self-panel singularity."""
    dr,dz=np.diff(rn),np.diff(zn);r=(rn[:-1]+rn[1:])/2;z=(zn[:-1]+zn[1:])/2
    ds=np.hypot(dr,dz);x,w=roots_legendre(12)
    out=np.zeros((mmax+1,len(r),len(r)));d=np.diag_indices(len(r))
    for t,b in zip(x/2,w/2):
        sr=r+t*dr;sz=z+t*dz
        one=harmonics(r[:,None],z[:,None]-sz,sr,mmax)
        two=harmonics(r[:,None],z[:,None]+sz-2*gap,sr,mmax)
        for m,(a,c) in enumerate(zip(one,two)):
            v=a-c
            v[d]+=np.log(abs(t))/(2*np.pi)
            out[m]+=b*v
    out[:,d[0],d[1]]+=(1+np.log(2))/(2*np.pi)
    out*=ds
    # Preserve the exact inherited m=0 discretization.
    out[0],_=surface_matrix(rn,zn,gap)
    return out

class FourierSurface:
    def __init__(self,gap,n,k,mmax=MODES,samples=129):
        if k<2*mmax+2 or k%4:raise ValueError('azimuth grid must resolve all modes and include quarter turns')
        self.gap=gap;self.n=n;self.k=k;self.mmax=mmax
        self.s,self.x,self.unit,_=cap_profiles(gap,n,samples=samples)
        self.images=image_profiles(self.s,self.x,n,gap)
        self.rn,self.zn=panels(n);s=self.s
        self.mat=matrices(self.rn,self.zn,gap,mmax)
        self.angles=azimuth(k)
        self.basis=np.exp(1j*np.arange(mmax+1)[:,None]*self.angles)
        self.basis[1:]*=2
        # EV-04 off-surface Gauss rule integrates the contour density.
        _,w=roots_legendre(16);ds=np.hypot(np.diff(self.rn),np.diff(self.zn))
        self.w=(ds[:,None]*w/2).ravel()
        self.sr=s.source_r;self.sz=s.source_z

    def solve_maps(self,case_names):
        maps=[];width=[]
        for c in case_names:
            p,u=map_profile(self.s,self.n,self.k,c);maps.append(p);width.append(u)
        maps=np.stack(maps,axis=0)
        # Numerical V boundary offset: D(s)=phi_ref-phi(s); D(anode)=0.
        coeff=np.fft.rfft(maps-MEAN,axis=-1)/self.k
        if np.max(abs(coeff[:,:,self.mmax+1:]),initial=0)>1e-12:raise ValueError('map has unresolved harmonics')
        coeff=coeff[:,:,:self.mmax+1].transpose(2,1,0)
        coeff[abs(coeff)<1e-13]=0.
        sigma=np.zeros_like(coeff)
        for m in range(self.mmax+1):
            sigma[m]=solve(self.mat[m],coeff[m])
        residual=np.max(abs(self.mat@sigma-coeff),axis=(0,1))
        w=np.repeat(sigma,16,axis=1)*self.w[None,:,None]
        return maps,width,w,residual

    def potential_modes(self,r,z,w):
        """Numerical vacuum drop from each mode and map, in V."""
        r,z=np.broadcast_arrays(r,z);r=r.ravel();z=z.ravel()
        out=np.zeros((len(r),w.shape[0],w.shape[2]),dtype=complex)
        # Separate real and imaginary weights; real matrix-vector operations.
        mmax=w.shape[0]-1
        for start in range(0,len(r),128):
            rr=r[start:start+128,None];zz=z[start:start+128,None]
            a=harmonics(rr,zz-self.sz,self.sr,mmax)
            b=harmonics(rr,zz+self.sz-2*self.gap,self.sr,mmax)
            for m,(x,y) in enumerate(zip(a,b)):
                if not np.any(w[m]):continue
                q=x-y
                out[start:start+len(rr),m]=-q@w[m].real-1j*(q@w[m].imag)
        return out

    def surface_response(self,w):
        s=self.s;n=self.n
        # Extrapolate the vacuum-side normal gradient, not density; match EV-07D.
        # Evaluate 5 different offsets, sharing the two nested offset sets.
        offsets=np.array([.04,.06,.08,.12,.18])
        rr=s.r[:3*n,None]+s.nr[:3*n,None]*offsets
        zz=s.z[:3*n,None]+s.nz[:3*n,None]*offsets
        # Differentiate the modal potential with a 0.001 nm centered step.
        h=.001
        plus=self.potential_modes(rr+h*s.nr[:3*n,None],zz+h*s.nz[:3*n,None],w)
        minus=self.potential_modes(rr-h*s.nr[:3*n,None],zz-h*s.nz[:3*n,None],w)
        deriv=(plus-minus).reshape(3*n,5,w.shape[0],w.shape[2])/(2*h)
        # Polynomial intercept of the normal derivative at zero.
        def intercept(sel):
            a=np.linalg.inv(np.vander(offsets[sel],3,increasing=True))[0]
            return np.einsum('j,ijmc->imc',a,deriv[:,sel])
        f=intercept([0,2,3]);f2=intercept([1,3,4])
        first=np.einsum('imc,ma->iac',f,self.basis).real
        ref=np.einsum('imc,ma->iac',f2,self.basis).real
        # The azimuthal gradient on the mathematical boundary follows directly
        # from its specified vacuum level; compute it independently below.
        return first,ref

    def profile_response(self,w):
        s=self.s;n=self.n;x=self.x[:,1:]
        pr=s.r[:n,None]+s.nr[:n,None]*x;pz=s.z[:n,None]+s.nz[:n,None]*x
        modes=self.potential_modes(pr,pz,w).reshape(n,x.shape[1],w.shape[0],w.shape[2])
        return np.einsum('ixmc,ma->iaxc',modes,self.basis).real

def emission(model,law,v,phi,field,profile):
    n=model.n;k=model.k;s=model.s
    ff=v*s.field[:3*n,None]+field;pp=phi[:3*n]
    if np.any(ff<=0) or np.any(4*Q*ff/pp**2>=1):raise BarrierDomain('field_outside_common_domain')
    g,t=sn_terms(ff,pp)
    # Ring area divided over uniform azimuth sectors: nm² × A/m² -> nA.
    current=np.exp(np.log(FN_A/pp)+2*np.log(ff*1e9)-2*np.log(t)-g)*s.area[:3*n,None]/k*1e-9
    if law=='planar_mg':return current
    # Same normal barrier and image approximations as EV-04B/C. Reuse
    # azimuth-degenerate cells exactly (uniform/ring control).
    for j in range(n):
        xx=model.x[j];image=model.images[j]
        if np.ptp(pp[j])<1e-13 and np.ptp(ff[j])<1e-13 and np.max(np.ptp(profile[j],axis=0))<1e-13:
            indices=[0]
        else:
            # Reflection symmetry and the pair's half-turn symmetry yield
            # identical local barriers; cache the sampled physical inputs.
            indices=range(k)
        cache={}
        for a in indices:
            key=(round(float(pp[j,a]),12),round(float(ff[j,a]),12),profile[j,a].round(11).tobytes())
            if key not in cache:
                y=np.r_[0.,v*model.unit[j,1:]+profile[j,a]]
                p=PchipInterpolator(xx,y,extrapolate=False)
                barrier=cap_barrier('both_anode',ff[j,a],1.,p,image,phi=pp[j,a])
                if law=='curved_mg':
                    logj=reference_terms(ff[j,a],pp[j,a],quadrature(barrier,xx[-1]))[2]
                elif law=='energy_resolved':
                    q=curved_supply(ff[j,a],pp[j,a],barrier,xx[-1])
                    logj=q.log_mg+np.log(q.ratios[3])
                else:raise ValueError(law)
                cache[key]=float(np.exp(logj)*s.area[j]/k*1e-9)
            current[j,a]=cache[key]
        if len(indices)==1:current[j]=current[j,0]
    return current

def forward(model,law,terminal,phi,field,profile):
    """Circuit-only forward solve. No inverse normalization to measured 10 nA."""
    v0=terminal-contact(MEAN,'coupled')
    # Terminal loss R*I: I from the forward calculation rather than a fit.
    v=v0
    for step in range(20):
        current=emission(model,law,v,phi,field,profile)
        new=v0-current.sum()*1e-9*R_SHANK
        if new<=0:raise BarrierDomain('nonpositive_vacuum_voltage')
        if abs(new-v)<1e-6:return v,current,step+1
        v=new
    raise BarrierDomain('circuit_not_converged')

class Vacuum3D:
    """Full 3D gradient of modal Laplace solution; no emitted beam charge."""
    def __init__(self,m,v,w):
        self.m=m;self.v=v;self.gap=m.gap
        active=np.flatnonzero(np.max(abs(w),axis=(1,2))>1e-15)
        self.w=w[:active[-1]+1] if len(active) else w[:1]
        s=m.s
        native=os.environ.get('EV07F_NATIVE')
        self.native=None
        if native:
            from ev07f_native import NativeFourier
            self.native=NativeFourier(native,m.gap,m.sr,m.sz,self.w[:,:,0])
        self.base=RingField(m.gap,v,s.source_r,s.source_z,np.zeros_like(s.source_r),
                           v*s.weights*s.source_r/np.pi)

    def modes(self,r,z):
        if self.native is not None:return self.native.modes(r,z)
        return self.m.potential_modes(r,z,self.w)[:,:,0]

    def drop(self,xyz):
        r=np.hypot(xyz[:,0],xyz[:,1]);a=np.arctan2(xyz[:,1],xyz[:,0])
        b=np.exp(1j*a[:,None]*np.arange(len(self.w)))
        b[:,1:]*=2
        return self.base.drop(r,xyz[:,2])+np.sum(self.modes(r,xyz[:,2])*b,axis=1).real

    def gradient(self,xyz):
        r=np.hypot(xyz[:,0],xyz[:,1]);z=np.minimum(xyz[:,2],self.gap)
        a=np.arctan2(xyz[:,1],xyz[:,0]);h=.001
        b=np.exp(1j*a[:,None]*np.arange(len(self.w)));b[:,1:]*=2
        g=self.base.gradient(r,z)
        if np.any(self.w):
            # Centered differences in r,z plus exact angular derivative of
            # the Fourier sum. Reflect negative r with phase shift pi.
            rr=np.r_[r+h,abs(r-h),r,r,r]
            zz=np.r_[z,z,z+h,z-h,z]
            d=self.modes(rr,zz).reshape(5,len(r),len(self.w))
            d[1]*=np.where((r<h)[:,None],(-1.)**np.arange(len(self.w)),1.)
            g[:,0]+=np.sum((d[0]-d[1])*b,axis=1).real/(2*h)
            g[:,1]+=np.sum((d[2]-d[3])*b,axis=1).real/(2*h)
            tang=np.divide(np.sum(d[4]*b*(1j*np.arange(len(self.w))),axis=1).real,
                           r,out=np.zeros_like(r),where=r>1e-9)
        else:tang=np.zeros_like(r)
        # Extremely near the axis, take the Cartesian derivative directly.
        result=np.column_stack((g[:,0]*np.cos(a)-tang*np.sin(a),
                                g[:,0]*np.sin(a)+tang*np.cos(a),g[:,1]))
        mask=r<1e-9
        if np.any(mask) and np.any(self.w):
            x=xyz[mask].copy();x[:,2]=z[mask]
            for i in (0,1):
                d=np.eye(3)[i]*h
                result[mask,i]=(self.drop(x+d)-self.drop(x-d))/(2*h)
        return result

def grouped(model,phi,current,groups,angular):
    n=model.n;k=model.k;s=model.s
    if k%angular:raise ValueError('azimuth grouping must divide the quadrature')
    mem=np.arange(n)*groups//n
    # Nearest equally spaced angular representative. For an even sector
    # stride, exact ties are split equally to preserve reflection symmetry.
    angles=azimuth(angular)
    delta=np.abs(np.angle(np.exp(1j*(model.angles[:,None]-angles))))
    nearest=np.isclose(delta,delta.min(axis=1,keepdims=True),rtol=0,atol=1e-12)
    shares=nearest/nearest.sum(axis=1,keepdims=True)
    picks=np.array([np.flatnonzero(mem==j)[np.sum(mem==j)//2] for j in range(groups)])
    ip=np.arange(angular)*(k//angular)
    weights=np.array([current[:n][mem==j].sum(axis=0)@shares for j in range(groups)]).ravel()
    pp=np.repeat(picks,angular);aa=np.tile(ip,groups);a=model.angles[aa]
    nr=s.nr[pp];nz=s.nz[pp]
    normals=np.column_stack((nr*np.cos(a),nr*np.sin(a),nz))
    starts=np.column_stack((s.r[pp]*np.cos(a),s.r[pp]*np.sin(a),s.z[pp]))+.16*normals
    origin=MEAN-phi[pp,aa]
    return starts,normals,origin,weights,pp,aa

def trajectories(field,starts,normals,origin,guess,rn,zn,*,rtol=2e-6):
    """Integrate representative 3D paths to first anode hit, energy checks."""
    n=len(starts)
    u=field.drop(starts)-origin
    if np.any(u<=0):raise BarrierDomain('nonpositive_launch_energy')
    vel=np.sqrt(2*ACCEL*u)[:,None]*normals
    guess=np.broadcast_to(np.asarray(guess),len(starts))
    def rhs(t,y):
        a=y.reshape(n,6)
        g=field.gradient(a[:,:3]);return (np.column_stack((a[:,3:],ACCEL*g))*guess[:,None]).ravel()
    def event(k):
        def hit(t,y):return y.reshape(n,6)[k,2]-field.gap
        hit.direction=1
        return hit
    def last(t,y):return np.min(y.reshape(n,6)[:,2])-field.gap-1e-6
    last.direction=1;last.terminal=True
    sol=solve_ivp(rhs,(0.,3.),np.column_stack((starts,vel)).ravel(),method='DOP853',
                  rtol=rtol,atol=rtol*.01,dense_output=True,
                  events=[event(k) for k in range(n)]+[last],max_step=.12)
    if not sol.success or any(len(sol.t_events[k])==0 for k in range(n)):
        raise BarrierDomain('trajectory_no_anode_hit')
    end=np.array([e[0] for e in sol.t_events[:n]])
    impact=[];err=0.
    # Check all accepted times before each impact and a dense time grid.
    for i,t in enumerate(end):
        times=np.unique(np.r_[sol.t[sol.t<t],np.linspace(0,t,32)])
        yy=sol.sol(times).reshape(n,6,-1)[i].T
        rr=np.hypot(yy[:,0],yy[:,1]);zz=yy[:,2]
        select=(zz<=0)&(zz>=zn[-1])
        if np.any(zz<zn[-1]) or np.any(rr[select]<=np.interp(zz[select],zn[::-1],rn[::-1])):
            raise BarrierDomain('trajectory_cathode_hit')
        kin=np.sum(yy[:,3:]**2,axis=1)/(2*ACCEL)
        pot=field.drop(yy[:,:3])-origin[i]
        if np.any(pot<=0):raise BarrierDomain('nonpositive_transport_energy')
        err=max(err,float(np.max(abs(kin-pot))))
        impact.append(yy[-1,:2])
    if err>max(5e-5*field.v,1e-5):raise BarrierDomain(f'trajectory_energy_residual_{err:.4g}')
    return np.array(impact),end*guess,err

def transport(model,case,v,phi,current,w,groups,angular,base_paths=None):
    starts,normals,origin,flux,pp,aa=grouped(model,phi,current,groups,angular)
    # Exact vacuum voltage scaling of empty uniform paths. Initial guesses use
    # original axisymmetric trajectory solver; these are not imposed on the ODE.
    from ev06_tip import trace
    if base_paths is None:
        p,_=trace(model.s,model.n,groups,12,.16);base_paths=p.flight_fs_at_1v
        if len(base_paths)!=groups:raise BarrierDomain('empty_trajectory_failure')
    guess=np.repeat(base_paths,angular)/np.sqrt(v)
    empty=Vacuum3D(model,v,np.zeros_like(w))
    # Uniform field is exactly axisymmetric. Compute representative meridional
    # paths once, then rotate their anode radius to each original azimuth.
    from ev06d_transport import retrace
    idx=np.arange(groups)*angular
    rz=np.column_stack((np.hypot(starts[idx,0],starts[idx,1]),starts[idx,2]))
    norm=np.column_stack((np.hypot(normals[idx,0],normals[idx,1]),normals[idx,2]))
    base=retrace(empty.base,rz,norm,guess[idx],12,rtol=2e-6)
    a=np.tile(azimuth(angular),groups)
    ref=np.repeat(base.impact_r,angular)[:,None]*np.column_stack((np.cos(a),np.sin(a)))
    if case=='uniform':
        impact=ref.copy();flight=np.repeat(base.flight,angular);err=base.energy_error
    elif case=='ring':
        # Axisymmetric control also uses the exact 3D evaluator on one
        # meridian; rotate (symmetry) instead of integrating identical paths.
        im,fl,err=trajectories(Vacuum3D(model,v,w),starts[idx],normals[idx],
                               origin[idx],guess[idx],model.rn[:3*model.n+1],model.zn[:3*model.n+1])
        rad=np.repeat(np.hypot(im[:,0],im[:,1]),angular)
        impact=rad[:,None]*np.column_stack((np.cos(a),np.sin(a)))
        flight=np.repeat(fl,angular)
    else:
        # The synthetic single map is reflection-symmetric; the pair is
        # reflection- and half-turn-symmetric. Integrate unique sectors only.
        # This is exact for these maps, and leaves the general 3D ODE intact.
        if angular%4 or case not in ('single','pair'):
            impact,flight,err=trajectories(Vacuum3D(model,v,w),starts,normals,origin,guess,
                                model.rn[:3*model.n+1],model.zn[:3*model.n+1])
        else:
            count=angular//(2 if case=='single' else 4)+1
            keep=(np.arange(groups)[:,None]*angular+np.arange(count)).ravel()
            im,fl,err=trajectories(Vacuum3D(model,v,w),starts[keep],normals[keep],
                                  origin[keep],guess[keep],model.rn[:3*model.n+1],model.zn[:3*model.n+1])
            j=np.arange(angular)
            if case=='single':
                mirror=np.minimum(j,angular-j)
                sign_x=np.ones(angular);sign_y=np.where(j<=angular//2,1,-1)
            else:
                half=angular//2;u=j%half;mirror=np.minimum(u,half-u)
                sign_x=np.where((j<=angular//4)|(j>3*angular//4),1,-1)
                sign_y=np.where(j<=half,1,-1)
            ids=(np.arange(groups)[:,None]*count+mirror).ravel()
            impact=im[ids]*np.tile(np.column_stack((sign_x,sign_y)),(groups,1))
            flight=fl[ids]
    weight=flux/flux.sum()
    centroid=weight@impact;refcent=weight@ref;shift=impact-ref
    cov=(impact-centroid).T@(weight[:,None]*(impact-centroid))
    evals=np.linalg.eigvalsh(cov)
    row=dict(path_status='ok',groups=groups,angular_groups=angular,
             energy_error_v=err,cap_flux_na=float(flux.sum()),
             unrepresented_flank_fraction=float(current[model.n:].sum()/current.sum()),
             centroid_x_nm=centroid[0],centroid_y_nm=centroid[1],
             uniform_path_centroid_x_nm=refcent[0],uniform_path_centroid_y_nm=refcent[1],
             patch_centroid_shift_nm=float(np.linalg.norm(centroid-refcent)),
             patch_rms_shift_nm=float(np.sqrt(weight@np.sum(shift**2,axis=1))),
             covariance_major_nm2=float(evals[-1]),covariance_minor_nm2=float(evals[0]),
             footprint_axis_ratio=float(np.sqrt(evals[-1]/evals[0])),
             max_flight_fs=float(max(flight)))
    points=[dict(group=j//angular,sector=j%angular,cap_panel=int(pp[j]),azimuth_index=int(aa[j]),
                 current_na=flux[j],impact_x_nm=impact[j,0],impact_y_nm=impact[j,1],
                 uniform_x_nm=ref[j,0],uniform_y_nm=ref[j,1],flight_fs=flight[j])
            for j in range(len(flux))]
    return row,points,base_paths

def scan_job(job):
    gap,n,k,case_names,laws,paths,groups,angular,axis_check=job
    m=FourierSurface(gap,n,k)
    maps,width,w,res=m.solve_maps(case_names)
    f,ref=m.surface_response(w)
    profile=m.profile_response(w)
    # Relative drop from the local vacuum level, not from cap mean.
    profile+=maps[:,:n,:].transpose(1,2,0)[:,:,None,:]-MEAN
    # Azimuth derivative of D(s)=MEAN-phi: extracting tangential component.
    freq=np.fft.fftfreq(k,1/k)
    az_field=np.fft.ifft(np.fft.fft(MEAN-maps,axis=-1)*1j*freq,axis=-1).real/m.s.r[None,:,None]
    previous=preceding();rows=[];path_rows=[];point_rows=[]
    base_paths=None
    # Independent old m=0 control with exactly zero beam.
    old=None
    if axis_check:
        from ev07e import LocalizedFixed
        old=LocalizedFixed(gap,n,8,12,.16,.12)
    for i,case in enumerate(case_names):
        phi=maps[i];a=m.s.area[:n,None]/k
        meta=dict(gap_nm=gap,mesh=n,azimuth=k,case=case,width_nm=width[i],
                  phi_mean_ev=float(np.sum(a*phi[:n])/m.s.area[:n].sum()),
                  phi_min_ev=float(phi.min()),phi_max_ev=float(phi.max()),
                  depression_area_nm2=float(np.sum(a*np.maximum(MEAN-phi[:n],0))/CONTRAST),
                  boundary_residual_v=float(res[i]),
                  normal_patch_max_v_nm=float(np.max(abs(f[:,:,i]))),
                  normal_patch_sensitivity_v_nm=float(np.max(abs(f[:,:,i]-ref[:,:,i]))),
                  azimuth_patch_max_v_nm=float(np.max(abs(az_field[i,:3*n]))))
        if old is not None and case in ('uniform','ring'):
            old.configure_case('uniform' if case=='uniform' else 'equal30',True)
        for law in laws:
            terminal=float(previous[gap,64,10,law]['terminal_v'])
            for mode in ('local','patch') if case!='uniform' else ('patch',):
                field=f[:,:,i] if mode=='patch' else np.zeros_like(f[:,:,i])
                d=profile[:,:,:,i] if mode=='patch' else np.zeros_like(profile[:,:,:,i])
                row=dict(**meta,law=law,mode=mode,terminal_v=terminal,status='not_run',
                         vacuum_v=np.nan,current_na=np.nan,iterations=0,effective_area_nm2=np.nan,
                         angular_flux_asymmetry=np.nan,axis_reference_na=np.nan,axis_rel_error=np.nan)
                try:
                    v,cur,it=forward(m,law,terminal,phi,field,d)
                    # Current-density maximum and current-weighted first azimuthal moment.
                    dens=cur/(m.s.area[:3*n,None]/k)
                    total=float(cur.sum())
                    moment=abs(np.sum(cur*np.exp(1j*m.angles)))/total
                    row.update(status='ok',vacuum_v=v,current_na=total,iterations=it,
                               effective_area_nm2=float(total/dens.max()),angular_flux_asymmetry=float(moment))
                    if old is not None and case in ('uniform','ring') and mode=='patch':
                        q=np.zeros_like(old.paths.r)
                        cap,flank,_=old.local_at(law,v,q,MEAN)
                        prior=float(np.sum(cap)+flank)
                        row.update(axis_reference_na=prior,axis_rel_error=total/prior-1)
                    if paths and law=='energy_resolved' and mode=='patch' and case in ('uniform','ring','single','pair'):
                        pr=dict(**meta,law=law,vacuum_v=v,path_status='not_run')
                        try:
                            p,points,base_paths=transport(m,case,v,phi,cur,w[:,:,i:i+1],groups,angular,base_paths)
                            pr.update(p)
                            point_rows.extend(dict(gap_nm=gap,mesh=n,azimuth=k,case=case,**x) for x in points)
                        except BarrierDomain as ex:pr['path_status']=str(ex)
                        path_rows.append(pr)
                        print('EV-07F paths',gap,n,k,case,pr['path_status'],flush=True)
                except BarrierDomain as ex:row['status']=str(ex)
                rows.append(row)
                print('EV-07F',gap,n,k,case,law,mode,row['status'],f"{row['current_na']:.6g}",flush=True)
    return rows,path_rows,point_rows

def plot_maps(n,k,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from types import SimpleNamespace
    rn,zn=panels(n);area=2*np.pi*(rn[1:]+rn[:-1])/2*np.hypot(np.diff(rn),np.diff(zn))
    s=SimpleNamespace(area=area,field=np.zeros(4*n))
    theta=(np.arange(k+1)-.5)*2*np.pi/k
    arc=np.linspace(0,CAP_LENGTH,n+1)
    fig,ax=plt.subplots(1,4,figsize=(11,3.3),subplot_kw={'projection':'polar'},layout='constrained')
    for a,c in zip(ax,('uniform','ring','single','pair')):
        phi,_=map_profile(s,n,k,c)
        image=a.pcolormesh(theta,arc,phi[:n],cmap='viridis',vmin=LOW,vmax=HIGH,shading='flat')
        a.set(title=c,rmax=CAP_LENGTH,rticks=[3,6,9]);a.tick_params(labelsize=8)
        a.set_rlabel_position(112.5)
    fig.colorbar(image,ax=ax,label='Local work function (eV)',shrink=.75)
    fig.suptitle('EV-07F · polar coordinate is cap arc length (nm), not projected radius')
    fig.savefig(out/'maps.png',dpi=150);plt.close(fig)

def plot(rows,paths,points,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cases=['uniform','ring','single','pair'];gaps=sorted({r['gap_nm'] for r in rows})
    fig,ax=plt.subplots(1,len(gaps),figsize=(5*len(gaps),4),squeeze=False,layout='constrained')
    for a,g in zip(ax[0],gaps):
        for i,mode in enumerate(('local','patch')):
            data=[next((r['current_na']/1000 for r in rows if r['gap_nm']==g and r['case']==c and r['law']=='energy_resolved' and r['mode']==('patch' if c=='uniform' else mode) and r['status']=='ok'),np.nan) for c in cases]
            a.bar(np.arange(4)+(i-.5)*.34,data,.34,label=mode)
        a.set_xticks(np.arange(4),cases);a.set(title=f'Gap {g} nm',ylabel='Forward current (µA)')
        a.legend(frameon=False);a.grid(axis='y',alpha=.2)
    fig.suptitle('EV-07F · equal depression area · energy-resolved · no beam charge')
    fig.savefig(out/'currents.png',dpi=150);plt.close(fig)
    if points:
        fig,ax=plt.subplots(len(gaps),4,figsize=(12,3*len(gaps)),squeeze=False,layout='constrained')
        for row,g in zip(ax,gaps):
            for a,c in zip(row,cases):
                p=[r for r in points if r['gap_nm']==g and r['case']==c]
                if not p:continue
                q=np.array([r['current_na'] for r in p])
                a.scatter([r['impact_x_nm'] for r in p],[r['impact_y_nm'] for r in p],
                          s=12+400*q/q.max(),c=q/q.max(),cmap='viridis',vmin=0,vmax=1,alpha=.72)
                a.axhline(0,color='.8',lw=.6);a.axvline(0,color='.8',lw=.6)
                a.set(title=f'{g} nm · {c}',xlabel='x (nm)',ylabel='y (nm)',aspect='equal')
            # Same axis limits for all maps at a given gap.
            lim=max(max(abs(t) for t in (a.get_xlim()+a.get_ylim())) for a in row)
            for a in row:a.set(xlim=(-lim,lim),ylim=(-lim,lim))
        fig.suptitle('Representative anode impact points · marker size/color ∝ relative flux')
        fig.savefig(out/'impacts.png',dpi=150);plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gaps',type=int,nargs='+',choices=(5,80),default=[5,80])
    p.add_argument('--mesh',type=int,default=48)
    p.add_argument('--azimuth',type=int,default=24)
    p.add_argument('--cases',nargs='+',choices=CASES,default=['uniform','ring','single','pair','half_single','sum_pair'])
    p.add_argument('--laws',nargs='+',choices=LAWS,default=list(LAWS))
    p.add_argument('--paths',action='store_true')
    p.add_argument('--native',action='store_true',help='optional C modal trajectory evaluator')
    p.add_argument('--groups',type=int,default=8)
    p.add_argument('--angular-groups',type=int,default=8)
    p.add_argument('--axis-check',action='store_true')
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--output',type=Path,default=Path('build/ev07f'))
    a=p.parse_args()
    if a.mesh<24 or a.workers<1 or a.groups<1 or a.groups>a.mesh or a.angular_groups<4 or a.azimuth%a.angular_groups:
        p.error('invalid resolution')
    if a.azimuth<2*MODES+2 or a.azimuth%4:p.error('azimuth must resolve modes and be a multiple of four')
    a.output.mkdir(parents=True,exist_ok=True)
    if a.native:
        from ev07f_native import build
        os.environ['EV07F_NATIVE']=str(build(a.output/'fourier-field.so'))
    jobs=[(g,a.mesh,a.azimuth,list(dict.fromkeys(a.cases)),list(dict.fromkeys(a.laws)),a.paths,a.groups,a.angular_groups,a.axis_check) for g in sorted(set(a.gaps))]
    rows=[];paths=[];points=[]
    def record(data):
        a1,a2,a3=data;rows.extend(a1);paths.extend(a2);points.extend(a3)
        rows.sort(key=lambda r:(r['gap_nm'],CASES.index(r['case']),LAWS.index(r['law']),r['mode']))
        write_csv(a.output/'scan.csv',rows)
        if paths:
            paths.sort(key=lambda r:(r['gap_nm'],CASES.index(r['case'])))
            # The status is always written, including failed trajectory cases.
            fields=list(dict.fromkeys(key for r in paths for key in r))
            write_csv(a.output/'paths.csv',[{key:r.get(key,np.nan) for key in fields} for r in paths])
        if points:write_csv(a.output/'impacts.csv',points)
    if a.workers==1:
        for j in jobs:record(scan_job(j))
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for task in as_completed([pool.submit(scan_job,j) for j in jobs]):record(task.result())
    plot(rows,paths,points,a.output)
    plot_maps(a.mesh,a.azimuth,a.output)
if __name__=='__main__':main()
