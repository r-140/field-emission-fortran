"""Axisymmetric Poisson Green response with frozen ballistic paths.

The conductor and plane keep the EV-02 Dirichlet conditions. The emitted
charge is deposited as regularized rings on Laplace ballistic paths. Current
per source group and residence time are iterated in the charged potential;
trajectory directions themselves are frozen. Not a full PIC solution.
"""
from dataclasses import dataclass

import numpy as np
from scipy.constants import elementary_charge, epsilon_0
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve
from scipy.special import ellipkm1, roots_legendre

from ev02_field import kernel,panels,surface_matrix
from ev03_reference import PHI,Q,FN_A,FN_B
from ev04 import cap_barrier,image_profiles,RADIUS
from ev04_barrier import BarrierDomain,quadrature,reference_terms
from ev04_potential import cap_profiles
from ev04c_supply import curved_supply,sn_terms
from ev05 import CONTACT,R_SHANK,terminal
from ev05_curve import LAWS
from ev06_planar import ACCEL

# V nm per electron (positive point-charge potential, not image self-energy Q).
COULOMB_EV_NM=elementary_charge/(4*np.pi*epsilon_0)*1e9
# nA * fs -> number of electrons in steady flight.
NA_FS_TO_ELECTRONS=1e-24/elementary_charge


def ring_kernel(r,z,sr,sz,gap,soft):
    """Positive-electron-magnitude ring potential per electron, grounded-plane image.

    Plummer regularization is a controlled smearing of the source kernel,
    not an exact thin-ring singular field evaluated on itself.
    """
    r=np.asarray(r).ravel();z=np.asarray(z).ravel()
    sr=np.asarray(sr);sz=np.asarray(sz)
    out=np.empty((len(r),len(sr)))
    for start in range(0,len(r),512):
        rr=r[start:start+512,None];zz=z[start:start+512,None]
        def term(dz):
            den=(rr+sr)**2+dz**2+soft**2
            # Azimuthal mean inverse separation, valid at either axis.
            return 2/np.pi*ellipkm1(((rr-sr)**2+dz**2+soft**2)/den)/np.sqrt(den)
        out[start:start+len(rr)]=COULOMB_EV_NM*(term(zz-sz)-term(zz+sz-2*gap))
    return out


def surface_influence(r,z,rnodes,znodes,gap,order=16):
    """The original single-layer influence integrated over each contour panel."""
    r=np.asarray(r).ravel();z=np.asarray(z).ravel()
    dr,dz=np.diff(rnodes),np.diff(znodes)
    rm,zm=rnodes[:-1]+dr/2,znodes[:-1]+dz/2
    ds=np.hypot(dr,dz)
    nodes,weights=roots_legendre(order)
    out=np.empty((len(r),len(ds)))
    for start in range(0,len(r),256):
        rr=r[start:start+256,None];zz=z[start:start+256,None]
        block=np.zeros((len(rr),len(ds)))
        for t,w in zip(nodes/2,weights/2):
            a,b=rm+t*dr,zm+t*dz
            block+=w*(kernel(rr,zz-b,a)-kernel(rr,zz+b-2*gap,a))
        out[start:start+len(rr)]=block*ds
    return out


def gradient(s,r,z,h=.002):
    # Finite difference of the original BEM potential in vacuum, not the
    # planar field approximation. Reflect r across the axis by symmetry.
    rr=np.array([abs(r+h),abs(r-h),abs(r),abs(r)])
    zz=np.array([z,z,z+h,z-h])
    v=s.drop(rr,zz)
    return np.array([v[0]-v[1],v[2]-v[3]])/(2*h)


def ballistic(s,p0,vel0):
    """Classical unit-voltage Newton trajectory until first anode hit."""
    def rhs(t,y):
        return np.r_[y[2:],ACCEL*gradient(s,y[0],y[1])]
    def anode(t,y):
        return y[1]-s.gap
    anode.terminal=True;anode.direction=1
    end=100+20*s.gap
    return solve_ivp(rhs,(0.,end),np.r_[p0,vel0],rtol=2e-6,atol=2e-8,
                     dense_output=True,events=anode,max_step=max(.25,s.gap/4))


@dataclass
class Paths:
    r:np.ndarray
    z:np.ndarray
    dt:np.ndarray
    group:np.ndarray
    unit_drop:np.ndarray
    energy_error:float
    flight_fs_at_1v:np.ndarray
    failures:tuple


def trace(s,n,groups=12,segments=16,launch=.16,*,contour=None):
    """Trace unit-voltage Laplace trajectories with energy-conserving launch.

    Zero-injection classical velocity from the cathode-to-launch potential.
    Ignore the unresolved transport region before the launch offset. Times for
    the empty-gap solution scale exactly as 1/sqrt(Vvac). All selected traces
    must hit the plane; failed groups are flagged, never silently deposited.
    """
    r=[];z=[];dt=[];group=[];errors=[];flights=[];fail=[]
    # Groups are contiguous actual cap panels; no charge is deposited from flank.
    membership=np.minimum(np.arange(n)*groups//n,groups-1)
    rn,zn=panels(n) if contour is None else contour
    # Check accepted integration and deposition nodes against cathode contour.
    def outside(y):
        zz=y[1];rr=abs(y[0]);select=(zz<=0)&(zz>=zn[3*n])
        boundary=np.interp(zz[select],zn[:3*n+1][::-1],rn[:3*n+1][::-1])
        return np.all(rr[select]>boundary)
    x,w=roots_legendre(segments)
    for k in range(groups):
        inds=np.flatnonzero(membership==k)
        j=inds[len(inds)//2]
        p0=np.array([s.r[j]+launch*s.nr[j],s.z[j]+launch*s.nz[j]])
        drop0=float(s.drop(*p0))
        if drop0<=0:
            fail.append(k);continue
        vel0=np.sqrt(2*ACCEL*drop0)*np.array([s.nr[j],s.nz[j]])
        # Trace from launch along actual Newtonian electrostatic acceleration.
        sol=ballistic(s,p0,vel0)
        if not sol.success or len(sol.t_events[0])!=1 or not outside(sol.y):
            fail.append(k);continue
        tmax=sol.t_events[0][0]; times=(x+1)*tmax/2
        y=sol.sol(times)
        u=s.drop(abs(y[0]),y[1]);kin=(y[2]**2+y[3]**2)/(2*ACCEL)
        if np.any(u<=0) or not np.all(np.isfinite(u)) or not outside(y):
            fail.append(k);continue
        errors.append(float(np.max(abs(kin-u))))
        r.extend(abs(y[0]));z.extend(y[1]);dt.extend(w*tmax/2)
        group.extend(np.full(segments,k));flights.append(tmax)
    r=np.array(r);z=np.array(z)
    return Paths(r,z,np.array(dt),np.array(group,dtype=int),s.drop(r,z),
                 max(errors,default=np.nan),np.array(flights),tuple(fail)),membership


class LocalEmission:
    """Common EV-06 emission evaluator for fixed and moving sources."""
    def local_rings(self,law,f,profile_drop,phi=PHI):
        """Ring-integrated currents; scalar phi preserves all legacy defaults."""
        s=self.s;n=self.n
        phi=np.broadcast_to(np.asarray(phi,dtype=float),f.shape)
        if np.any(~np.isfinite(phi)) or np.any(phi<=0):
            raise BarrierDomain('invalid_work_function')
        if np.any(f<=0) or np.any(4*Q*f/phi**2>=1):
            raise BarrierDomain('field_outside_common_domain')
        # Local MG uses the same SN action and supply factors as EV-03.
        g,t=sn_terms(f,phi)
        planar=np.exp(np.log(FN_A/phi)+2*np.log(f*1e9)-2*np.log(t)-g)*s.area[:3*n]*1e-9
        if law=='planar_mg':
            cap=planar[:n]
        else:
            d=profile_drop()
            cap=[]
            for j in range(n):
                profile=PchipInterpolator(self.x[j],np.r_[0.,d[j]],extrapolate=False)
                barrier=cap_barrier('both_anode',f[j],1.,profile,self.images[j],phi=phi[j],
                                    radius=getattr(self,'cap_radius',RADIUS))
                if law=='curved_mg':
                    logj=reference_terms(f[j],phi[j],quadrature(barrier,self.x[j,-1],getattr(self,'action_order',64)))[2]
                elif law=='energy_resolved':
                    a=curved_supply(f[j],phi[j],barrier,self.x[j,-1],
                                    order=getattr(self,'energy_order',32),
                                    action_order=getattr(self,'action_order',64))
                    logj=a.log_mg+np.log(a.ratios[3])
                else:
                    raise ValueError(law)
                # Same ring area in nm², local current density in A/m² -> nA.
                cap.append(np.exp(logj)*s.area[j]*1e-9)
            cap=np.array(cap)
        return cap,planar[n:]

    def local_fields(self,law,f,profile_drop,phi=PHI):
        cap,flank=self.local_rings(law,f,profile_drop,phi)
        group=np.bincount(self.membership,weights=cap,minlength=self.groups)
        return group,float(flank.sum()),f



class Model(LocalEmission):
    def __init__(self,gap,n=64,groups=12,segments=16,launch=.16,soft=.12):
        self.gap=gap;self.n=n;self.groups=groups;self.segments=segments;self.launch=launch;self.soft=soft
        self.s,self.x,self.unit,self.profiles=cap_profiles(gap,n)
        s=self.s
        self.images=image_profiles(s,self.x,n,gap)
        self.paths,self.membership=trace(s,n,groups,segments,launch)
        p=self.paths
        if not len(p.r):
            raise ValueError('No valid ballistic paths')
        rn,zn=panels(n); mat,_=surface_matrix(rn,zn,gap)
        np.testing.assert_allclose(mat@s.field,np.ones(len(s.field)),atol=1e-9)
        # Negative charge in vacuum has direct potential -Kq. Induced conductor
        # charge is solved so the perturbation vanishes at all cathode panels.
        direct=ring_kernel(s.r,s.z,p.r,p.z,gap,soft)
        self.induced=solve(mat,direct)
        self.boundary_residual=float(np.max(abs(mat@self.induced-direct)))
        # Positive induced surface charge lowers extracting field by sigma/eps0.
        # For profile barrier corrections evaluate the same BEM single layer.
        x=self.x[:,1:]
        pr=s.r[:n,None]+s.nr[:n,None]*x
        pz=s.z[:n,None]+s.nz[:n,None]*x
        influence=surface_influence(pr,pz,rn,zn,gap)
        self.profile_response=influence@self.induced-ring_kernel(pr,pz,p.r,p.z,gap,soft)
        self.path_response=surface_influence(p.r,p.z,rn,zn,gap)@self.induced-ring_kernel(p.r,p.z,p.r,p.z,gap,soft)
        # All rows are derivatives per positive electron-count weight. The
        # zero-charge state exactly reproduces the old vacuum potential.
        self.state=np.zeros(len(p.r))

    def local(self,law,v,q):
        s=self.s;n=self.n
        f=v*s.field[:3*n]-(self.induced@q)[:3*n]
        # Delegate the unchanged emission law to the same evaluator used by
        # the moving-path decorator in EV-06D.
        return self.local_fields(law,f,lambda: v*self.unit[:,1:]+(self.profile_response@q).reshape(n,-1))

    def deposit(self,v,q,group):
        p=self.paths
        potential=v*p.unit_drop+self.path_response@q
        if np.any(potential<=0) or not np.all(np.isfinite(potential)):
            raise BarrierDomain('nonpositive_transport_energy')
        # Fixed path arc lengths, updated ballistic speed from conservation of
        # energy in the charged potential. Residence time times emitted flux
        # gives deposited electron count. Directions/paths remain frozen.
        dt=p.dt*np.sqrt(p.unit_drop/potential)
        return NA_FS_TO_ELECTRONS*group[p.group]*dt,dt,potential

    def screening_deficits(self,v,q,f):
        return (float(np.max(abs(self.path_response@q)/(v*self.paths.unit_drop))),
                float(1-f[0]/(v*self.s.field[0])))

    def solve(self,law,applied,delta=CONTACT,resistance=R_SHANK,limit=35):
        q=np.zeros(len(self.paths.r));total=0.
        mixing=.65
        baseline=None
        last=np.inf
        for k in range(limit):
            v=applied-terminal(0.,delta,resistance,total)
            try:
                group,flank,f=self.local(law,v,q)
                emitted=group.sum()+flank
                missing=(group[list(self.paths.failures)].sum() if self.paths.failures else 0.)+flank
                # Preserve flank current but omit source charge from flank and
                # failed paths. Too much uncovered flux invalidates the run.
                if missing/emitted>.005:
                    raise BarrierDomain('uncovered_transport_flux')
                wanted,dt,u=self.deposit(v,q,group)
            except BarrierDomain as ex:
                return dict(status=str(ex),iterations=k+1)
            if baseline is None:
                baseline=emitted
            charge_error=float(np.linalg.norm(wanted-q,ord=1)/max(np.linalg.norm(wanted,ord=1),1e-30))
            ierror=abs(emitted-total)/max(emitted,1e-30)
            if max(charge_error,ierror)<2e-4:
                # The fixed paths are considered a weak-charge approximation
                # only. Record how much the potential/surface field changed.
                potential_deficit,field_deficit=self.screening_deficits(v,q,f)
                return dict(status='ok' if potential_deficit<=.15 and field_deficit<=.1 else 'strong_charge_frozen_path',
                            iterations=k+1,poisson_na=emitted,vacuum_v=v,field_v_nm=f[0],
                            field_deficit=field_deficit,path_potential_deficit=potential_deficit,
                            charge_electrons=float(wanted.sum()),charge_residual=charge_error,
                            current_residual=ierror,uncovered_fraction=missing/emitted,
                            initial_na=baseline,flight_fs_max=float(np.bincount(self.paths.group,weights=dt).max()))
            err=max(charge_error,ierror)
            if err>last*1.1:
                mixing=max(.15,mixing*.6)
            q=(1-mixing)*q+mixing*wanted;total=(1-mixing)*total+mixing*emitted
            last=err
        return dict(status='unconverged',iterations=limit)

    def prescribed(self,law,v,target):
        """One prescribed-current *linear* response using Laplace trajectories."""
        q=np.zeros(len(self.paths.r));group,flank,f=self.local(law,v,q)
        i=group.sum()+flank
        q,dt,_=self.deposit(v,q,group*(target/i))
        return dict(target_prescribed_charge_electrons=float(q.sum()),
                    target_prescribed_apex_deficit=float((self.induced@q)[0]/f[0]))
