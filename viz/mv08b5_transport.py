"""Alternative stationary iteration and independent ray integration for MV-08B.5."""
from concurrent.futures import ProcessPoolExecutor
import ctypes as ct
import os
import subprocess

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre

from ev06_planar import ACCEL
from ev06_tip import COULOMB_EV_NM, NA_FS_TO_ELECTRONS
from mv08b import ROOT, BASE, read
from mv08b_report import write
from mv08b5 import GeometryPair, GAP


def compile_kernel(out):
    out.mkdir(parents=True,exist_ok=True)
    lib=(out/'b5_drop.so').resolve()
    subprocess.run([os.environ.get('FC','gfortran'),'-std=f2008','-O3','-fPIC','-shared',
                    '-J',str(out),ROOT/'src/mv08b5_potential.f90','-o',lib],check=True)
    return lib


class Kernel:
    def __init__(self,path):
        self.fn=ct.CDLL(str(path)).b5_drop
        vector=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
        self.fn.argtypes=[ct.c_int,ct.c_int,ct.c_double,ct.c_double]+[vector]*7
        self.fn.restype=None

    def potential(self,v,s,h,soft,w):
        data=[np.ascontiguousarray(t,dtype=float).ravel() for t in (s,h,soft,w)]
        m=len(data[0])
        if not all(len(t)==m for t in data):
            raise ValueError('inconsistent ring lengths')
        def drop(r,z):
            x,y=[np.ascontiguousarray(t,dtype=float).ravel() for t in (r,z)]
            if len(x)!=len(y):
                raise ValueError('inconsistent target lengths')
            result=np.empty(len(x))
            self.fn(len(x),m,GAP,v,x,y,*data,result)
            return result
        return drop


def ray(drop,start,normal,segments,outside,dx):
    # Physical time in fs. Use a central potential difference (nm) for
    # acceleration instead of elliptic-integral derivatives and scaled time.
    def rhs(t,state):
        r,z,vr,vz=state
        p=drop([r+dx,r-dx,r,r],[z,z,z+dx,z-dx])
        return vr,vz,ACCEL*(p[0]-p[1])/(2*dx),ACCEL*(p[2]-p[3])/(2*dx)
    def hit(t,state):
        return state[1]-GAP
    hit.terminal=True
    hit.direction=1
    u0=drop(*start)[0]
    if not u0>0:
        raise ValueError('invalid launch potential')
    y0=np.r_[start,normal*np.sqrt(2*ACCEL*u0)]
    sol=solve_ivp(rhs,(0.,200.),y0,events=hit,method='RK45',rtol=1e-9,atol=1e-11,
                  dense_output=True,max_step=.25)
    if not sol.success or sol.status!=1 or not outside(*sol.y[:2]):
        raise ValueError('unresolved independent trajectory')
    # Gauss-Legendre residence nodes on this ray's own time interval.
    flight=sol.t[-1]
    t,w=roots_legendre(segments)
    r,z,vr,vz=sol.sol((t+1)*flight/2)
    if not outside(r,z):
        raise ValueError('returning ray')
    kinetic=(vr**2+vz**2)/(2*ACCEL)
    energy=np.max(abs(kinetic-drop(r,z)))
    if not energy<.001:
        raise ValueError(f'independent ray energy check failed: {energy} at {start}')
    return abs(r),z,w*flight/2,abs(sol.y[0,-1]),flight,energy


def close(task):
    row,lib,dx=task
    model=GeometryPair(float(row['radius_nm']),float(row['aspect']))
    v=float(row['voltage_v'])
    kernel=Kernel(lib)
    s=model.s
    # Start with a vacuum solve. The first source update is unrelaxed.
    r=z=q=np.empty(0)
    for k in range(25):
        # Re-solve the Dirichlet problem directly at each step. The matrix,
        # surface quadrature and ER emission law are shared with the pilot.
        beam=kernel.potential(0.,r,z,np.full(len(q),model.soft),2*COULOMB_EV_NM*q/np.pi)
        rhs=v+beam(s.r,s.z)
        coeff=np.linalg.solve(model.matrix,rhs)
        residual=np.max(abs(model.matrix@coeff-rhs))
        if not residual<1e-8:
            raise ValueError('independent boundary residual')
        def profile():
            response=model.influence@(v*s.field-coeff)+beam(model.pr,model.pz)
            return v*model.unit[:,1:]+response.reshape(model.n,-1)
        flux,flank,_=model.emission('energy_resolved',coeff[:3*model.n],profile)
        drop=kernel.potential(v,np.r_[s.source_r,r],np.r_[s.source_z,z],
                              np.r_[np.zeros(len(s.source_r)),np.full(len(q),model.soft)],
                              np.r_[coeff[model.panel_index]*model.panel_weights,2*COULOMB_EV_NM*q/np.pi])
        paths=[ray(drop,x,n,model.segments,model.outside,dx)
               for x,n in zip(model.starts,model.normals)]
        a,b,dt,hit,flight,energy=map(np.asarray,zip(*paths))
        # Steady represented charge in electron counts. Replace all rays
        # and charges at once, with no B.3 seeding or adaptive relaxation.
        charge=(flux[:,None]*dt*NA_FS_TO_ELECTRONS).ravel()
        if k:
            dq=np.sum(abs(charge-q))/charge.sum()
            pos=np.max(np.hypot(a.ravel()-r,b.ravel()-z))
            if dq<1e-5 and pos<1e-4:
                break
        r,z,q=a.ravel(),b.ravel(),charge
    else:
        raise ValueError('independent iteration did not converge')
    if flank/(flank+flux.sum())>.005:
        raise ValueError('unrepresented flank')
    ref=dict(poisson_current_na=flux.sum()+flank,poisson_first_ring_v_nm=coeff[0],
             poisson_spot_rms_nm=np.sqrt(np.average(hit**2,weights=flux)),
             poisson_weighted_flight_fs=np.average(flight,weights=flux),
             charge_electrons=charge.sum())
    ans=dict(run_id=row['run_id'],dx_nm=dx,iterations=k+1,charge_residual=dq,
             position_nm=pos,energy_v=max(energy),boundary_v=residual,**ref)
    for key,value in ref.items():
        ans['rel_'+key]=value/float(row[key])-1
    print(row['run_id'],k+1,ans['rel_poisson_current_na'],flush=True)
    return ans


def transport(base,out,workers):
    lib=compile_kernel(out)
    rows=[r for r in read(base/'runs.csv') if r['law']=='energy_resolved' and r['status']=='ok']
    tasks=[(r,lib,2e-4) for r in rows]
    tasks.extend((r,lib,1e-4) for r in rows if float(r['aspect'])==400)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results=list(pool.map(close,tasks))
    write(out/'transport.csv',results)
