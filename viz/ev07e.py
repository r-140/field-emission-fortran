"""EV-07E: localized work-function contrast, size/location scans and re-traced beams.

All patch maps are synthetic axisymmetric profiles at equal cap-area mean.
Target-conditioned and genuine forward results are separately labeled.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from dataclasses import dataclass
from pathlib import Path
import os

import numpy as np
from scipy.optimize import brentq

from ev02 import GAPS
from ev03 import LEVELS,write_csv
from ev04_barrier import BarrierDomain
from ev05_curve import LAWS
from ev06d import preceding,FIELDS as MOVING_FIELDS
from ev06d_native import build
from ev06d_transport import MovingModel,retrace
from ev07 import moving_refs,contact,FIELDS
from ev07d import PatchBoundary,PatchModel,MEAN,LOW,HIGH

# Original sphere-on-cone cap: 4 nm radius, 135 degree meridional angle.
# Geometry comes from ev02_field.panels; these are synthetic patch coordinates.
CAP_LENGTH=4.*3*np.pi/4

@dataclass(frozen=True)
class Case:
    width_nm:float
    contrast_ev:float
    center_nm:float
    sign:int=-1

# Mean 4.94 eV and 0.50 eV excursion use EV-07D's representative clean-W
# endpoints (W(111) 4.44 eV, W(110) 5.44 eV; Derry et al. 2015,
# doi:10.1116/1.4934685). Widths, center locations, reduced contrasts
# and compensating halo are synthetic sensitivity parameters, not measurements.
CASES={
    'uniform':Case(2.,0.,0.),
    'base':Case(2.,.50,0.),
    'narrow':Case(1.,.50,0.),
    'wide':Case(4.,.50,0.),
    'weak':Case(2.,.125,0.),
    'medium':Case(2.,.25,0.),
    'ring15':Case(2.,.50,1.5),
    'ring30':Case(2.,.50,3.),
    'high':Case(2.,.50,0.,1),
    'equal15':Case(0.,.50,1.5),
    'equal30':Case(0.,.50,3.),
}
SWEEP=tuple(c for c in CASES if not c.startswith('equal'))
AREA_MATCHED=('wide','equal15','equal30')
TRANSPORT=('uniform','base','narrow','ring30')

def profile_from_case(s,n,p):
    phi=np.full(len(s.field),MEAN)
    if p.contrast_ev==0:return phi
    # Gaussian FWHM in arc length before taper and compensation; reflection
    # yields zero pole slope for annular profiles as well as centered patches.
    u=(np.arange(n)+.5)/n;arc=u*CAP_LENGTH
    sig=p.width_nm/(2*np.sqrt(2*np.log(2.)))
    bump=np.exp(-.5*((arc-p.center_nm)/sig)**2)+np.exp(-.5*((arc+p.center_nm)/sig)**2)
    taper=(1-u*u)**2
    center=np.average(bump,weights=s.area[:n]*taper)
    shape=taper*(bump-center)
    shape/=shape.max()
    # Fix the positive lobe's peak excursion and the discrete cap-area mean.
    # Do not silently clip the compensating halo.
    phi[:n]+=p.sign*p.contrast_ev*shape
    if phi.min()<LOW-1e-10 or phi.max()>HIGH+1e-10:
        raise ValueError('synthetic profile outside clean-W sensitivity endpoints')
    return phi

def lobe_area(s,n,phi,p):
    # Area-equivalent of the signed work-function excursion, not I/Jmax.
    if p.contrast_ev==0:return 0.
    return float(s.area[:n]@np.maximum(0.,p.sign*(phi[:n]-MEAN))/p.contrast_ev)

def resolved_case(s,n,case):
    p=CASES[case]
    if not case.startswith('equal'):return p
    # Hold peak contrast and integrated depression area fixed against the
    # wide centered map; annular geometry requires a different width.
    reference=CASES['wide']
    area=lobe_area(s,n,profile_from_case(s,n,reference),reference)
    def residual(width):
        q=Case(width,p.contrast_ev,p.center_nm,p.sign)
        return lobe_area(s,n,profile_from_case(s,n,q),q)-area
    width=brentq(residual,.25,2.,xtol=1e-10)
    return Case(width,p.contrast_ev,p.center_nm,p.sign)

def work_map(s,n,case):
    return profile_from_case(s,n,resolved_case(s,n,case))

def metadata(model,case):
    n=model.n;s=model.s;p=resolved_case(s,n,case)
    phi=model.phi_map[:n];area=s.area[:n]
    return dict(width_nm=p.width_nm,contrast_ev=p.contrast_ev,center_nm=p.center_nm,
                sign=p.sign,contrast_lobe_area_nm2=lobe_area(s,n,model.phi_map,p),phi_mean_ev=float(np.average(phi,weights=area)),
                phi_min_ev=float(phi.min()),phi_max_ev=float(phi.max()),
                phi_apex_ev=float(phi[0]),low_phi_area_fraction=float(area[phi<MEAN-1e-10].sum()/area.sum()),
                patch_field_max_abs_v_nm=float(np.max(abs(model.patch_field))),
                patch_field_apex_v_nm=float(model.patch_field[0]),
                patch_field_offset_sensitivity_v_nm=model.patch_field_sensitivity,
                patch_boundary_residual_v=model.patch_boundary_residual)

class LocalizedFixed(PatchModel):
    def configure_case(self,case,enabled):
        key=(case,enabled)
        if getattr(self,'localized_case',None)==key:return
        self.localized_case=key
        self.configure_map(MEAN,work_map(self.s,self.n,case),enabled)

    def screening_deficits(self,v,q,f):
        # Use the patch-corrected empty-gap energy and field; isolate charge
        # rather than interpreting the intrinsic patch field as beam screening.
        empty=v*self.paths.unit_drop+self.patch_path
        return (float(np.max(abs(self.path_response@q)/empty)),
                float(1-f[0]/(v*self.s.field[0]+self.patch_field[0])))

    def diagnostic(self,law,applied,target):
        a=self.conditioned(law,applied,target,MEAN)
        row=dict(status=a['status'],**{k:a.get(k,np.nan) for k in FIELDS},
                 effective_area_nm2=np.nan,apex_quarter_current_fraction=np.nan,
                 charge_apex_deficit=np.nan)
        if a['status']=='ok':
            n=self.n;s=self.s
            total=float(self.cap_currents.sum()+self.flank_currents.sum())
            density=np.r_[self.cap_currents,self.flank_currents]/s.area[:3*n]
            row.update(effective_area_nm2=float(total/density.max()),
                       apex_quarter_current_fraction=float(self.cap_currents[:n//4].sum()/total),
                       charge_apex_deficit=float(1-self.last_field[0]/(a['vacuum_v']*s.field[0]+self.patch_field[0])))
        return row

class LocalizedMoving(PatchBoundary,MovingModel):
    def configure_case(self,case):
        self.configure_map(MEAN,work_map(self.s,self.n,case),True)

    def electrostatics(self,v,r,z,q):
        # Reuse the zero-perturbation beam Dirichlet solve. Add the separate
        # static patch single-layer density only to the physical vacuum field.
        # The returned uniform+beam normal field receives the patch derivative
        # in emission(), NOT the patch single-layer density.
        sigma,coeff,field,boundary=super().electrostatics(v,r,z,q)
        nsrc=len(self.s.source_r)
        field.weight[:nsrc]+=self.patch_coeff[self.panel_index]*self.panel_weights
        return sigma,coeff,field,max(boundary,self.patch_boundary_residual)

    def emission(self,law,f,profile_drop):
        return self.local_fields(law,f+self.patch_field,
                                 lambda:profile_drop()+self.patch_profile,
                                 phi=self.phi_map[:3*self.n])

    def launch_surface_drop(self):
        return self.patch_launch_surface_drop

    def empty_apex_field(self,v):
        return v*self.s.field[0]+self.patch_field[0]

    def path_controls(self,v,final):
        """Compare patch-only and beam deflection at the SAME final V and weights."""
        p=self.paths;q=np.zeros_like(p.r)
        _,_,uniform,_=MovingModel.electrostatics(self,v,p.r,p.z,q)
        _,_,patched,_=self.electrostatics(v,p.r,p.z,q)
        guess=p.flight_fs_at_1v/np.sqrt(v)
        empty_uniform=retrace(uniform,self.starts,self.normals,guess,self.segments,
                              outside=self.outside,rtol=self.rtol)
        empty_patch=retrace(patched,self.starts,self.normals,guess,self.segments,
                            outside=self.outside,rtol=self.rtol,surface_drop=self.launch_surface_drop())
        tol=max(5e-5*v,1e-5)
        if max(empty_uniform.energy_error,empty_patch.energy_error)>tol:
            raise BarrierDomain('empty_trajectory_energy_residual')
        weights=final['groups']/final['groups'].sum()
        def rms(x):return float(np.sqrt(np.sum(weights*x*x)))
        patch_diff=empty_patch.impact_r-empty_uniform.impact_r
        beam_diff=final['impact']-empty_patch.impact_r
        # Same group and Gauss time fraction, not matched laboratory time.
        patch_path=np.hypot(empty_patch.r-empty_uniform.r,empty_patch.z-empty_uniform.z)
        beam_path=np.hypot(final['r']-empty_patch.r,final['z']-empty_patch.z)
        return dict(patch_impact_rms_nm=rms(patch_diff),beam_impact_rms_nm=rms(beam_diff),
                    patch_impact_max_nm=float(np.max(abs(patch_diff))),beam_impact_max_nm=float(np.max(abs(beam_diff))),
                    patch_path_max_nm=float(np.max(patch_path)),beam_path_max_nm=float(np.max(beam_path)),
                    patch_mean_impact_shift_nm=float(weights@patch_diff),
                    patch_weighted_flight_shift_percent=float(100*weights@(empty_patch.flight/empty_uniform.flight-1)))

CONTROL_KEYS=('patch_impact_rms_nm','beam_impact_rms_nm','patch_impact_max_nm','beam_impact_max_nm',
              'patch_path_max_nm','beam_path_max_nm','patch_mean_impact_shift_nm','patch_weighted_flight_shift_percent')

def scan_job(job):
    gap,target,n,groups,cases,laws=job
    m=LocalizedFixed(gap,n,groups,16,.16,.12)
    old=preceding();moving=moving_refs();rows=[]
    for case in cases:
        for enabled in ([True] if case=='uniform' else [False,True]):
            m.configure_case(case,enabled)
            meta=metadata(m,case)
            for law in laws:
                p=old[gap,64,target,law];v=float(p['terminal_v'])
                a=m.diagnostic(law,v,target)
                rows.append(dict(gap_nm=gap,target_na=target,mesh=n,groups=groups,case=case,
                                 mode='patch' if enabled else 'local',law=law,terminal_v=v,**meta,**a,
                                 ev05_reference_na=float(p['laplace_circuit_na']),
                                 ev06b_reference_na=float(p['poisson_na']),
                                 ev06d_reference_na=moving.get((gap,target,law),np.nan)))
                print(f'EV-07E sweep {gap} nm, {case}, {enabled}, {law}: {a["status"]}',flush=True)
    return rows

def transport_job(job):
    gap,target,n,groups,case,laws=job
    old=preceding();fixed=LocalizedFixed(gap,n,groups,16,.16,.12)
    moving=LocalizedMoving(gap,n,groups,16,.16,.12)
    fixed.configure_case(case,True);moving.configure_case(case)
    meta=metadata(moving,case);rows=[]
    for law in laws:
        p=old[gap,64,target,law];v=float(p['terminal_v'])
        a=fixed.forward(law,v,MEAN,'coupled')
        final={}
        b=moving.solve(law,v,delta=contact(MEAN,'coupled'),
                       initial_current=a.get('poisson_na'),diagnostics=final.update)
        controls={k:np.nan for k in CONTROL_KEYS};control_status='not_resolved'
        if b['status']=='ok':
            try:
                controls=moving.path_controls(b['vacuum_v'],final);control_status='ok'
            except BarrierDomain as ex:
                control_status=str(ex)
        # Compare actual forward operating points rather than target-normalized
        # currents. Failures are retained and never enter a relative statistic.
        ratio=b['poisson_na']/a['poisson_na'] if a['status']=='ok' and b['status']=='ok' else np.nan
        rows.append(dict(gap_nm=gap,target_na=target,mesh=n,groups=groups,case=case,
                         law=law,terminal_v=v,**meta,
                         fixed_status=a['status'],fixed_na=a.get('poisson_na',np.nan),
                         fixed_field_deficit=a.get('field_deficit',np.nan),
                         moving_status=b['status'],moving_iterations=b['iterations'],
                         **{k:b.get(k,np.nan) for k in MOVING_FIELDS},
                         moving_to_fixed=ratio,collected_na=final.get('collected_na',np.nan),
                         path_control_status=control_status,**controls))
        print(f'EV-07E forward {gap} nm, {case}, {law}: {a["status"]}/{b["status"]}, ratio={ratio:.6g}',flush=True)
    return rows

def plot(rows,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,3,figsize=(13,4.2),layout='constrained')
    selectors=[('width_nm',('narrow','base','wide'),'Patch FWHM parameter (nm)'),
               ('contrast_ev',('weak','medium','base'),'Peak work-function depression (eV)'),
               ('center_nm',('base','ring15','ring30'),'Patch center arc length (nm)')]
    for a,(key,cases,label) in zip(ax,selectors):
        for gap in sorted({r['gap_nm'] for r in rows}):
            for mode in ('local','patch'):
                rr=sorted([r for r in rows if r['law']=='energy_resolved' and r['case'] in cases
                           and r['gap_nm']==gap and r['mode']==mode and r['status']=='ok'],key=lambda r:r[key])
                if rr:a.plot([r[key] for r in rr],[1/r['required_fraction'] for r in rr],
                             'o--' if mode=='local' else 'o-',label=f'{gap} nm {mode}')
        a.set(xlabel=label,yscale='log',ylabel='Unmasked / measured current')
        a.grid(alpha=.2)
    if ax[0].get_legend_handles_labels()[0]:ax[0].legend(frameon=False,fontsize=8)
    fig.suptitle('EV-07E · energy-resolved · measured-current-conditioned')
    fig.savefig(out/'sweep.png',dpi=150);plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=('scan','transport'),default='scan')
    p.add_argument('--gaps',type=int,nargs='+',choices=GAPS,default=[5,80])
    p.add_argument('--levels',type=int,nargs='+',choices=LEVELS,default=[10])
    p.add_argument('--cases',nargs='+',choices=CASES)
    p.add_argument('--laws',nargs='+',choices=LAWS,default=list(LAWS))
    p.add_argument('--mesh',type=int,default=64)
    p.add_argument('--groups',type=int,default=12)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--native',action='store_true')
    p.add_argument('--output',type=Path,default=Path('build/ev07e'))
    a=p.parse_args()
    if a.workers<1 or a.mesh<24 or not 1<=a.groups<=a.mesh:p.error('invalid mesh/groups/workers')
    cases=tuple(dict.fromkeys(a.cases or (SWEEP if a.mode=='scan' else TRANSPORT)))
    laws=tuple(dict.fromkeys(a.laws));out=a.output;out.mkdir(parents=True,exist_ok=True)
    if a.native:os.environ['EV06D_NATIVE']=str(build(out/'ring-field.so'))
    if a.mode=='scan':
        jobs=[(g,t,a.mesh,a.groups,cases,laws) for g in sorted(set(a.gaps)) for t in sorted(set(a.levels))]
        run=scan_job
    else:
        jobs=[(g,t,a.mesh,a.groups,c,laws) for g in sorted(set(a.gaps)) for t in sorted(set(a.levels)) for c in cases]
        run=transport_job
    rows=[]
    def record(data):
        rows.extend(data)
        rows.sort(key=lambda r:(r['gap_nm'],r['target_na'],list(CASES).index(r['case']),r.get('mode',''),LAWS.index(r['law'])))
        write_csv(out/(a.mode+'.csv'),rows)
    if a.workers==1:
        for j in jobs:record(run(j))
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for f in as_completed([pool.submit(run,j) for j in jobs]):record(f.result())
    if a.mode=='scan':plot(rows,out)
if __name__=='__main__':main()
