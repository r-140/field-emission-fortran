"""EV-07D: smooth axisymmetric work-function patches, local and electrostatic ablations.

A work-function contrast changes the vacuum electron energy boundary, not the
metal Fermi level. Fixed classical paths and the EV-07 target-conditioned
charge normalization remain explicit approximations.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path

import numpy as np
from scipy.linalg import solve

from ev02 import GAPS
from ev02_field import panels,surface_matrix
from ev03 import LEVELS,write_csv
from ev04_barrier import BarrierDomain
from ev05_curve import LAWS
from ev06_tip import NA_FS_TO_ELECTRONS
from ev06d import ROOT,preceding
from ev06d_transport import RingField
from ev07 import WorkFunctionModel,moving_refs,contact,FIELDS

# Clean W(111) and W(110) representative work-function endpoints (eV):
# Derry, Kern & Worth, JVST A 33, 060801 (2015), doi:10.1116/1.4934685;
# values tabulated in Table I of doi:10.1149/1945-7111/ae0553.
# The continuous profiles below are synthetic, NOT measured crystallography.
LOW,HIGH=4.44,5.44
MEAN=(LOW+HIGH)/2
CASES=('baseline','uniform_mean','high_apex_local','low_apex_local','high_apex_patch','low_apex_patch')

def work_map(s,n,case):
    """Same cap-area mean for both smooth locations; no discontinuous edges."""
    if case=='baseline':
        # Li et al. 2025, doi:10.1038/s41467-025-60607-6, nominal W 4.5 eV.
        return 4.5,np.full(len(s.field),4.5)
    phi=np.full(len(s.field),MEAN)
    if case=='uniform_mean':return MEAN,phi
    if case not in CASES:raise ValueError(case)
    # u is the normalized meridional angle on the original spherical cap.
    # Shape has zero slope at the pole and joins the uniform flank smoothly.
    u=(np.arange(n)+.5)/n
    taper=(1-u*u)**2
    mode=np.cos(np.pi*u)
    center=np.average(mode,weights=s.area[:n]*taper)
    shape=taper*(mode-center)
    shape/=np.max(abs(shape))
    # Exactly equal discrete cap-area means, opposite spatial assignments.
    sign=1 if case.startswith('high') else -1
    phi[:n]+=sign*(HIGH-LOW)/2*shape
    return MEAN,phi

class PatchBoundary:
    """Shared EV-07D boundary response for fixed and re-traced paths."""
    def configure_map(self,ref,phi_map,enabled):
        self.ref=float(ref);self.phi_map=np.asarray(phi_map,dtype=float)
        if self.phi_map.shape!=self.s.field.shape or not np.all(np.isfinite(self.phi_map)) or np.any(self.phi_map<=0):
            raise ValueError('invalid vacuum-level map')
        n=self.n;s=self.s
        self.patch_field=np.zeros(3*n);self.patch_profile=np.zeros_like(self.unit[:,1:])
        self.patch_path=np.zeros_like(self.paths.r);self.patch_boundary_residual=0.
        self.patch_field_sensitivity=0.
        self.patch_reference_field=np.zeros(3*n)
        self.patch_coeff=np.zeros_like(s.field)
        self.patch_launch_surface_drop=np.zeros(self.groups)
        if not enabled:return
        # D = phi_ref-U_vac (numerical volts); D(s)=-delta_phi, D(anode)=Vvac.
        # Solve the linear single-layer response to the boundary voltage jump.
        # Positive local work function means negative D on the surface.
        rn,zn=panels(n);mat,_=surface_matrix(rn,zn,self.gap)
        dphi=self.phi_map-self.ref
        coeff=solve(mat,dphi)
        self.patch_coeff=coeff
        self.patch_boundary_residual=float(np.max(abs(mat@coeff-dphi)))
        # Reuse the same panel quadrature as the reference potential. A single
        # layer with a nonconstant boundary does NOT have field=surface charge:
        # extrapolate the *vacuum-side normal derivative* of the patch potential.
        raw=s.weights/np.repeat(s.field,len(s.weights)//len(s.field))
        weights=raw*np.repeat(coeff,len(raw)//len(coeff))*s.source_r/np.pi
        patch=RingField(self.gap,0.,s.source_r,s.source_z,np.zeros_like(s.source_r),weights)
        def normal_derivative(offsets):
            x=np.asarray(offsets);r=s.r[:3*n,None]+s.nr[:3*n,None]*x
            z=s.z[:3*n,None]+s.nz[:3*n,None]*x
            g=patch.gradient(r.ravel(),z.ravel()).reshape(3*n,len(x),2)
            gn=g[...,0]*s.nr[:3*n,None]+g[...,1]*s.nz[:3*n,None]
            # Extrapolate a smooth off-surface derivative with 3 points.
            return np.linalg.solve(np.vander(x,3,increasing=True),gn.T)[0]
        self.patch_field=normal_derivative([.04,.08,.12])
        self.patch_reference_field=normal_derivative([.06,.12,.18])
        self.patch_field_sensitivity=float(np.max(abs(self.patch_field-self.patch_reference_field)))
        x=self.x[:,1:]
        pr=s.r[:n,None]+s.nr[:n,None]*x
        pz=s.z[:n,None]+s.nz[:n,None]*x
        # Relative drop from each local surface; adding dphi avoids double
        # counting: phi(s) - [D(x)-D(s)] = phi_ref - D(x).
        rr,zz=pr.ravel(),pz.ravel()
        # Limit the dense ring-kernel temporary arrays on refined surfaces.
        response=np.concatenate([patch.drop(rr[i:i+128],zz[i:i+128])
                                 for i in range(0,len(rr),128)])
        self.patch_profile=response.reshape(x.shape)+dphi[:n,None]
        # Fixed-path residence times use the launch representative's local
        # vacuum-level offset (not the cap mean) in the kinetic energy.
        picks=[np.flatnonzero(self.membership==j)[np.sum(self.membership==j)//2]
               for j in range(self.groups)]
        self.patch_launch_surface_drop=-dphi[picks]
        self.patch_path=patch.drop(self.paths.r,self.paths.z)+dphi[picks][self.paths.group]



class PatchModel(PatchBoundary,WorkFunctionModel):
    def configure(self,case):
        # The map and its electrostatic response depend on geometry, not law.
        if getattr(self,'case',None)==case:return
        self.case=case;ref,phi_map=work_map(self.s,self.n,case)
        self.configure_map(ref,phi_map,case.endswith('_patch'))

    def local_at(self,law,v,q,phi):
        n=self.n;s=self.s
        f=v*s.field[:3*n]-(self.induced@q)[:3*n]+self.patch_field
        cap,flank=self.local_rings(law,f,lambda:v*self.unit[:,1:]+
                                    (self.profile_response@q).reshape(n,-1)+self.patch_profile,
                                    phi=self.phi_map[:3*n])
        self.cap_currents=cap
        self.flank_currents=flank
        self.last_field=f
        return np.bincount(self.membership,weights=cap,minlength=self.groups),float(flank.sum()),f

    def deposit(self,v,q,group):
        p=self.paths
        potential=v*p.unit_drop+self.path_response@q+self.patch_path
        if np.any(potential<=0) or not np.all(np.isfinite(potential)):
            raise BarrierDomain('nonpositive_transport_energy')
        # Along unchanged paths, residence time follows local kinetic energy.
        dt=p.dt*np.sqrt(p.unit_drop/potential)
        return NA_FS_TO_ELECTRONS*group[p.group]*dt,dt,potential

    def study(self,law,applied,target,case,forward=False):
        self.configure(case)
        # WorkFunctionModel uses the mean/reference contact voltage and
        # normalizes emission to measured current before depositing charge.
        a=self.conditioned(law,applied,target,self.ref)
        row=dict(status=a['status'],**{k:a.get(k,np.nan) for k in FIELDS},
                 phi_reference_ev=self.ref,phi_apex_ev=float(self.phi_map[0]),
                 phi_cap_mean_ev=float(np.average(self.phi_map[:self.n],weights=self.s.area[:self.n])),
                 phi_cap_min_ev=float(self.phi_map[:self.n].min()),
                 phi_cap_max_ev=float(self.phi_map[:self.n].max()),
                 patch_boundary_residual_v=self.patch_boundary_residual,
                 patch_apex_field_v_nm=float(self.patch_field[0]),
                 patch_field_offset_sensitivity_v_nm=self.patch_field_sensitivity,
                 field_apex_v_nm=np.nan,charge_apex_deficit=np.nan,cap_current_fraction=np.nan,
                 effective_area_nm2=np.nan,apex_quarter_current_fraction=np.nan,
                 forward_status='not_requested',forward_na=np.nan)
        rings=[]
        if a['status']=='ok':
            n=self.n;cap=self.cap_currents;s=self.s
            total=float(cap.sum()+self.flank_currents.sum())
            # I/Jmax effective emitting area, not geometric active area.
            dens=np.r_[cap,self.flank_currents]/s.area[:3*n]
            empty_apex=a['vacuum_v']*s.field[0]+self.patch_field[0]
            row.update(field_apex_v_nm=float(self.last_field[0]),
                       charge_apex_deficit=float(1-self.last_field[0]/empty_apex),
                       cap_current_fraction=float(cap.sum()/total),
                       effective_area_nm2=float(total/dens.max()),
                       apex_quarter_current_fraction=float(cap[:max(1,n//4)].sum()/total))
            for j in range(n):
                rings.append(dict(ring=j,theta_rad=(j+.5)/n*3*np.pi/4,area_nm2=s.area[j],
                                  phi_ev=self.phi_map[j],field_v_nm=self.last_field[j],
                                  patch_field_v_nm=self.patch_field[j],
                                  current_na=cap[j],normalized_flux=cap[j]/total))
        if forward:
            b=self.forward(law,applied,self.ref,'coupled')
            row.update(forward_status=b['status'],forward_na=b.get('poisson_na',np.nan))
        return row,rings

def run(job):
    gap,target,cases,n,forward=job
    m=PatchModel(gap,n,12,16,.16,.12)
    old=preceding();moving=moving_refs();rows=[];profiles=[]
    for case in cases:
        for law in LAWS:
            p=old[gap,64,target,law]
            v=float(p['terminal_v'])
            a,rings=m.study(law,v,target,case,forward)
            prefix=dict(gap_nm=gap,target_na=target,mesh=n,case=case,law=law)
            row=dict(**prefix,terminal_v=v,**a,ev05_reference_na=float(p['laplace_circuit_na']),
                     ev06b_reference_na=float(p['poisson_na']),ev06d_reference_na=moving.get((gap,target,law),np.nan))
            rows.append(row);profiles.extend(dict(**prefix,**r) for r in rings)
            print(f'EV-07D {gap} nm, {target:g} nA, {case}, {law}: {a["status"]}, eta={a["required_fraction"]:.5g}',flush=True)
    return rows,profiles

def summarize(rows,out):
    summary=[]
    for case in CASES:
        for law in LAWS:
            rr=[r for r in rows if r['case']==case and r['law']==law]
            if not rr:continue
            ok=[r for r in rr if r['status']=='ok']
            frac=np.array([r['required_fraction'] for r in ok])
            summary.append(dict(case=case,law=law,points=len(rr),resolved=len(ok),
                                median_current_to_target=float(np.median(1/frac)) if len(frac) else np.nan,
                                median_required_fraction=float(np.median(frac)) if len(frac) else np.nan,
                                median_effective_area_nm2=float(np.median([r['effective_area_nm2'] for r in ok])) if ok else np.nan,
                                median_apex_quarter_current_fraction=float(np.median([r['apex_quarter_current_fraction'] for r in ok])) if ok else np.nan))
    write_csv(out/'summary.csv',summary)

def plot(rows,profiles,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,3,figsize=(14,4.4),layout='constrained')
    gap=min(r['gap_nm'] for r in rows);target=min(r['target_na'] for r in rows)
    law='energy_resolved'
    for case in CASES:
        rr=sorted([r for r in profiles if r['case']==case and r['law']==law and r['gap_nm']==gap and r['target_na']==target],key=lambda r:r['ring'])
        if rr:
            theta=[r['theta_rad']*180/np.pi for r in rr]
            ax[0].plot(theta,[r['phi_ev'] for r in rr],label=case)
            ax[1].plot(theta,[r['field_v_nm'] for r in rr])
            ax[2].plot(theta,[r['normalized_flux'] for r in rr])
    ax[0].set(ylabel='Work function (eV)',xlabel='Cap angle (deg)')
    ax[1].set(ylabel='Normal field (V/nm)',xlabel='Cap angle (deg)')
    ax[2].set(ylabel='Fraction of total current per ring',xlabel='Cap angle (deg)',yscale='log')
    for a in ax:a.grid(alpha=.2)
    ax[0].legend(fontsize=7,frameon=False)
    fig.suptitle(f'EV-07D target-conditioned profiles · {gap} nm, {target:g} nA · {law}')
    fig.savefig(out/'profiles.png',dpi=150);plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gaps',type=int,nargs='+',choices=GAPS,default=[5,80])
    p.add_argument('--levels',type=int,nargs='+',choices=LEVELS,default=[10])
    p.add_argument('--cases',nargs='+',choices=CASES,default=list(CASES))
    p.add_argument('--mesh',type=int,default=64)
    p.add_argument('--forward',action='store_true')
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--output',type=Path,default=Path('build/ev07d'))
    a=p.parse_args()
    if a.workers<1 or a.mesh<24:p.error('workers must be positive, mesh >=24')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    jobs=[(g,t,tuple(dict.fromkeys(a.cases)),a.mesh,a.forward) for g in sorted(set(a.gaps)) for t in sorted(set(a.levels))]
    rows=[];profiles=[]
    def record(data):
        rr,pp=data;rows.extend(rr);profiles.extend(pp)
        rows.sort(key=lambda r:(r['gap_nm'],r['target_na'],CASES.index(r['case']),LAWS.index(r['law'])))
        write_csv(out/'conditioned.csv',rows)
        if profiles:write_csv(out/'rings.csv',profiles)
        summarize(rows,out)
    if a.workers==1:
        for j in jobs:record(run(j))
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for f in as_completed([pool.submit(run,j) for j in jobs]):record(f.result())
    plot(rows,profiles,out)

if __name__=='__main__':main()
