"""MV-08B: fixed-vacuum curved/energy-resolved moving-charge controls.

Every law closes its own charge, profile and trajectories. Checkpoint each
run independently; timeouts and barrier-domain failures are not currents.
"""
import argparse
import csv
from dataclasses import asdict, dataclass, replace
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from ev03_reference import PHI
from ev04_barrier import BarrierDomain
from ev06d import FIELDS
from ev06d_transport import retrace
from ev06d_native import build
from mv06_tip import PairedModel

ROOT=Path(__file__).resolve().parents[1]
LAWS=('fn','planar_mg','curved_mg','energy_resolved')
# Inherited MV-06B Li-type W: uniform representative PHI=4.50 eV; tip
# radius 4 nm, height 1600 nm, same EV-02 panels, not new fitted parameters.
RADIUS_NM=4.
HEIGHT_NM=1600.


@dataclass(frozen=True)
class Controls:
    mesh:int=32
    groups:int=6
    segments:int=12
    launch_nm:float=.16
    soft_nm:float=.12
    rtol:float=1e-7
    max_step:float=.12
    tolerance:float=2e-4
    profile_samples:int=129
    action_order:int=64
    energy_order:int=32


BASE=Controls()
# All one-factor repeats change only the named control. Two levels in the
# pilot are sensitivity indicators; the full study adds a third level.
STUDIES={
    'mesh':('mesh',24,48),
    'launch_groups':('groups',4,8),
    'residence_quadrature':('segments',8,16),
    'launch_offset':('launch_nm',.20,.12),
    'softening':('soft_nm',.16,.08),
    'trajectory_step':('max_step',.18,.06),
    'ode_tolerance':('rtol',2e-7,5e-8),
    'nonlinear_tolerance':('tolerance',4e-4,1e-4),
    'profile_samples':('profile_samples',97,193),
    'action_quadrature':('action_order',48,96),
    'energy_quadrature':('energy_order',24,64),
}


def controls_for(study,level):
    if study=='base':
        return BASE
    field,lo,hi=STUDIES[study]
    return replace(BASE,**{field:lo if level=='coarse' else hi})


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def source_voltages():
    """Use only the original MV06/MV07 base-grid voltages, never a new mesh field."""
    rows=read(ROOT/'experiments/mv06/tip-pairs.csv')+read(ROOT/'experiments/mv07cd/new-tip-runs.csv')
    out={}
    for r in rows:
        if int(r['mesh'])!=32:
            continue
        key=(int(r['gap_nm']),float(r['nominal_first_ring_v_nm']))
        v=float(r['voltage_v'])
        if key in out and not math.isclose(out[key],v,rel_tol=1e-10):
            raise ValueError('archive fixed-voltage mismatch')
        out[key]=v
    return out


def archive_seeds():
    """Same-law base-mesh currents only as numerical starting guesses."""
    rows=read(ROOT/'experiments/mv06/tip-pairs.csv')+read(ROOT/'experiments/mv07cd/new-tip-runs.csv')
    return {(int(r['gap_nm']),float(r['nominal_first_ring_v_nm']),r['law']):float(r['poisson_na'])
            for r in rows if r['mesh']=='32' and r['status']=='ok'}


def job_id(job):
    # Reuse an identical configuration requested by more than one campaign.
    keys=('gap_nm','nominal_first_ring_v_nm','voltage_v','law','controls')
    payload={k:job[k] for k in keys}
    return hashlib.sha256(json.dumps(payload,sort_keys=True).encode()).hexdigest()[:20]


def make_job(gap,nominal,law,c=BASE,offset=0.,study='base',level='base'):
    v=source_voltages()[gap,nominal]*math.exp(offset)
    job=dict(gap_nm=gap,nominal_first_ring_v_nm=nominal,voltage_v=v,
             law=law,controls=asdict(c),bias_log_offset=offset,study=study,level=level)
    job['run_id']=job_id(job)
    return job


def campaign(name):
    jobs=[]
    if name in ('pilot','full'):
        for gap in (5,80):
            for f in (6.,8.):
                for law in LAWS:
                    jobs.append(make_job(gap,f,law))
        # Two step sizes for fixed-geometry bias derivative at the central point.
        for gap in (5,80):
            for law in LAWS:
                for h in (.01,.005):
                    for offset in (-h,h):
                        jobs.append(make_job(gap,8.,law,offset=offset,study='bias_derivative',
                                             level=f'{offset:+g}'))
        # Independently vary controls at 8 V/nm. The full campaign repeats both
        # levels at both gaps; the pilot does one finer/closer level at 5 nm.
        for gap in ((5,80) if name=='full' else (5,)):
            for law in ('curved_mg','energy_resolved'):
                for study in STUDIES:
                    if law=='curved_mg' and study=='energy_quadrature':
                        continue
                    for level in (('coarse','fine') if name=='full' else ('fine',)):
                        jobs.append(make_job(gap,8.,law,controls_for(study,level),
                                             study=study,level=level))
    if name=='qualification':
        # Selected three-level tests at both gaps. Unlike the full campaign,
        # only grid and group count get both sides of BASE. At 80 nm, also
        # quantify independent launch-offset and softening changes.
        for gap in (5,80):
            for law in ('curved_mg','energy_resolved'):
                jobs.append(make_job(gap,8.,law))
                for study in ('mesh','launch_groups'):
                    for level in ('coarse','fine'):
                        jobs.append(make_job(gap,8.,law,controls_for(study,level),
                                             study=study,level=level))
                if gap==80:
                    for study in ('launch_offset','softening'):
                        jobs.append(make_job(gap,8.,law,controls_for(study,'fine'),
                                             study=study,level='fine'))
    if name in ('high','full'):
        for law in LAWS:
            jobs.append(make_job(80,13.,law))
            # The exact controls used by the interrupted MV-07D repeat.
            high=Controls(mesh=64,groups=12,segments=16,launch_nm=.08,
                          soft_nm=.06,rtol=5e-8,max_step=.08,tolerance=1e-4)
            jobs.append(make_job(80,13.,law,high,study='high_combined',level='fine'))
    return jobs


class CurvedPair(PairedModel):
    """Reuse the inherited LocalEmission laws, capture actual final ring currents."""

    def __init__(self,gap,controls,*,geometry=None):
        c=controls
        self.action_order=c.action_order
        self.energy_order=c.energy_order
        super().__init__(gap,c.mesh,c.groups,c.segments,c.launch_nm,c.soft_nm,c.rtol,
                         profile_samples=c.profile_samples,geometry=geometry)
        self.last_rings=None

    def local_rings(self,law,f,profile_drop,phi=PHI):
        cap,flank=super().local_rings(law,f,profile_drop,phi)
        # Capture the actual final profile-dependent emission evaluation.
        # Reconstructing from the final field alone is invalid for curved laws.
        self.last_rings=(np.array(cap),np.array(flank))
        return cap,flank

    def observables(self,cap,flank,group,radii,flight,f):
        total=float(cap.sum()+flank.sum())
        collected=float(group.sum())
        if not np.isfinite(total) or total<=0 or collected<=0:
            raise BarrierDomain('invalid_observable_current')
        if not np.isclose(cap.sum(),collected,rtol=1e-10,atol=0.):
            raise BarrierDomain('cap_flux_mismatch')
        # I/J_first is an area proxy: I includes the small untraced flank;
        # use the same local-ring current density and area at the first ring.
        area=total*self.s.area[0]/cap[0]
        # Axisymmetric flux-weighted anode radial moments of represented cap
        # trajectories only. No invented optical contribution from the flank.
        rms=float(np.sqrt(np.average(radii**2,weights=group)))
        order=np.argsort(radii)
        cum=np.cumsum(group[order])/collected
        r90=float(radii[order[np.searchsorted(cum,.9)]])
        return dict(current_na=total,collected_na=collected,flank_na=float(flank.sum()),
                    uncovered_fraction=float(flank.sum()/total),first_ring_v_nm=float(f[0]),
                    area_nm2=float(area),spot_rms_nm=rms,spot_r90_nm=r90,
                    weighted_flight_fs=float(np.average(flight,weights=group)))

    def paired_full(self,job):
        c=Controls(**job['controls']);law=job['law'];v=job['voltage_v']
        row=dict(job);row.pop('controls');row.update(asdict(c),phi_ev=PHI,
                  radius_nm=RADIUS_NM,height_nm=HEIGHT_NM,bias_condition='fixed_vacuum',
                  laplace_status='not_run',poisson_status='not_run')
        p=self.paths
        try:
            _,coeff,field,boundary=self.electrostatics(v,p.r,p.z,np.zeros(len(p.r)))
            group,flank,f=self.emission(law,coeff[:3*self.n],lambda:v*self.unit[:,1:])
            cap,cone=self.last_rings
            paths=retrace(field,self.starts,self.normals,p.flight_fs_at_1v/np.sqrt(v),
                          self.segments,outside=self.outside,rtol=self.rtol,max_step=c.max_step,
                          surface_drop=self.launch_surface_drop())
            lap=self.observables(cap,cone,group,paths.impact_r,paths.flight,f)
            if lap['uncovered_fraction']>.005 or paths.energy_error>max(5e-5*v,1e-5):
                raise BarrierDomain('invalid_empty_gap_comparator')
            row.update(laplace_status='ok',laplace_energy_error_v=paths.energy_error,
                       laplace_boundary_residual_v=boundary,
                       **{'laplace_'+k:a for k,a in lap.items()})
        except BarrierDomain as ex:
            return dict(row,laplace_status=str(ex),status='laplace_unresolved')
        captured={}
        seed=archive_seeds().get((job['gap_nm'],job['nominal_first_ring_v_nm'],law))
        # Only the historical same-law current may seed a high-field run;
        # otherwise use a fraction of this law's independently computed I_L.
        guesses=[min(seed,lap['current_na'])] if seed and job['nominal_first_ring_v_nm']>=10 else []
        guesses += ([.35*lap['current_na'],.12*lap['current_na']] if job['nominal_first_ring_v_nm']>=10
                    else [lap['current_na']])
        attempts=[]
        for guess in dict.fromkeys(guesses):
            captured.clear()
            ans=self.solve(law,v,delta=0.,resistance=0.,initial_current=guess,
                           iteration_tolerance=c.tolerance,max_step=c.max_step,
                           initial_mixing=.5 if job['nominal_first_ring_v_nm']>=10 else .85,
                           diagnostics=captured.update)
            attempts.append(f'{guess:.9g}:{ans["status"]}')
            if ans['status']=='ok':
                break
        row.update(seed_attempts=';'.join(attempts),poisson_status=ans['status'],
                   iterations=ans['iterations'],**{k:ans.get(k) for k in FIELDS})
        if ans['status']!='ok':
            return dict(row,status='poisson_unresolved')
        # The last ring evaluation and final diagnostic trajectories are from
        # the accepted fixed-point iteration. Charge and energy residuals are
        # checked by MovingModel.solve and retained separately in this row.
        cap,cone=self.last_rings
        po=self.observables(cap,cone,captured['groups'],captured['impact'],
                            captured['flight'],captured['cap_field'])
        if not np.isclose(po['current_na'],ans['poisson_na'],rtol=1e-10,atol=0):
            raise BarrierDomain('final_current_mismatch')
        row.update(status='ok',**{'poisson_'+k:a for k,a in po.items()})
        # Optical/field profiles on actual respective cap and group nodes.
        row['poisson_cap_field_profile']=captured['cap_field'].tolist()
        row['poisson_impact_profile']=captured['impact'].tolist()
        row['poisson_group_flux_profile']=captured['groups'].tolist()
        return row


def revision(native):
    # Include active source contents and the archive voltage/seed files.
    h=hashlib.sha256()
    for path in (sorted((ROOT/'viz').glob('*.py'))+sorted((ROOT/'viz/native').glob('*.c'))+
                 [ROOT/'experiments/mv06/tip-pairs.csv',ROOT/'experiments/mv07cd/new-tip-runs.csv']):
        if path.name=='mv08b_report.py':
            continue
        h.update(str(path.relative_to(ROOT)).encode());h.update(path.read_bytes())
    # A native and a SciPy checkpoint are not interchangeable. Include
    # dependency versions to keep resumed datasets consistent.
    import scipy
    h.update(f'{np.__version__}:{scipy.__version__}:{native}'.encode())
    return h.hexdigest()


def atomic_json(path,data):
    temp=path.with_suffix('.tmp')
    temp.write_text(json.dumps(data,sort_keys=True,allow_nan=False)+'\n')
    temp.replace(path)


def execute(job,destination):
    """One isolated child process: checkpoint only an ended solve."""
    start=time.monotonic()
    try:
        model=CurvedPair(job['gap_nm'],Controls(**job['controls']))
        row=model.paired_full(job)
    except (ValueError,RuntimeError,ArithmeticError) as ex:
        row=dict(job, status='solver_error',error=str(ex),laplace_status='unknown',
                 poisson_status='unknown',**job['controls'])
        row.pop('controls')
    row['elapsed_s']=time.monotonic()-start
    atomic_json(destination,row)


def run_jobs(jobs,out,workers,timeout,native,retry):
    """Resume exactly matched complete checkpoints; kill only timed-out child."""
    out.mkdir(parents=True,exist_ok=True)
    records=out/'records';records.mkdir(exist_ok=True)
    rev=revision(native)
    manifest=out/'manifest.json'
    if manifest.exists():
        if json.loads(manifest.read_text())['revision']!=rev:
            raise ValueError('solver source or dependency version changed; choose fresh output')
    else:
        atomic_json(manifest,dict(revision=rev,backend='native' if native else 'scipy'))
    if native:
        os.environ['EV06D_NATIVE']=str(build(out/'ring-field.so'))
    else:
        os.environ.pop('EV06D_NATIVE',None)
    unique={job['run_id']:job for job in jobs}
    pending=[];results={}
    for run_id,job in unique.items():
        dest=records/(run_id+'.json')
        if dest.exists():
            row=json.loads(dest.read_text())
            if row['run_id']!=run_id:
                raise ValueError('checkpoint identity mismatch')
            if retry and row['status']!='ok':
                pending.append(job)
            else:
                results[run_id]=row
        else:
            pending.append(job)
    active={}
    try:
        while pending or active:
            while pending and len(active)<workers:
                job=pending.pop(0)
                dest=records/(job['run_id']+'.json')
                # Remove only a previous failed checkpoint when explicitly retrying.
                dest.unlink(missing_ok=True)
                payload=json.dumps(job)
                proc=subprocess.Popen([sys.executable,str(Path(__file__).resolve()),
                    '--worker',payload,str(dest)],env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
                active[job['run_id']]=(proc,time.monotonic(),job,dest)
            for run_id,(proc,start,job,dest) in list(active.items()):
                code=proc.poll()
                timed_out=code is None and time.monotonic()-start>timeout
                if code is None and not timed_out:
                    continue
                if timed_out:
                    proc.kill();proc.wait()
                if not dest.exists():
                    row=dict(job,**job['controls'],status='timeout' if timed_out else 'worker_error',
                             laplace_status='unknown',poisson_status='unknown',
                             elapsed_s=time.monotonic()-start)
                    row.pop('controls')
                    atomic_json(dest,row)
                row=json.loads(dest.read_text())
                results[run_id]=row
                print(f'{len(results)}/{len(unique)} {job["gap_nm"]} nm F={job["nominal_first_ring_v_nm"]} '
                      f'{job["law"]} {job["study"]} {job["level"]}: {row["status"]} '
                      f'I_P={row.get("poisson_current_na","-")} ({row["elapsed_s"]:.1f}s)',flush=True)
                del active[run_id]
            if active: time.sleep(.2)
    finally:
        for proc,_,_,_ in active.values():
            if proc.poll() is None:proc.kill();proc.wait()
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('pilot','qualification','full','high'),default='pilot')
    parser.add_argument('--output',type=Path,default=ROOT/'build/mv08b')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--timeout',type=float,default=300)
    parser.add_argument('--native',action='store_true')
    parser.add_argument('--retry',action='store_true')
    parser.add_argument('--worker',nargs=2,help=argparse.SUPPRESS)
    a=parser.parse_args()
    if a.worker:
        execute(json.loads(a.worker[0]),Path(a.worker[1]));return
    if a.workers<1 or a.timeout<=0:parser.error('positive workers and timeout required')
    jobs=campaign(a.campaign)
    rows=run_jobs(jobs,a.output,a.workers,a.timeout,a.native,a.retry)
    from mv08b_report import export
    export(jobs,rows,a.output)


if __name__=='__main__':
    main()
