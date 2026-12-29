"""EV-07H: independent resolution and source-model sensitivities of EV-07G.

The solver and three emission strategies remain unchanged. A shared baseline is
evaluated once; every study varies exactly one control. Missing/failed points
are not silently omitted. Checkpoints identify the actual solver and inputs.
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, asdict, replace
import hashlib
import json
from pathlib import Path
import math
import os
import numpy as np

from ev04_barrier import BarrierDomain
from ev05_curve import LAWS
from ev06d import preceding
from ev07g import Model, Native, build, metrics, trace, LAUNCH

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / 'experiments/ev07g'
HERE = ROOT / 'experiments/ev07h'

@dataclass(frozen=True)
class Controls:
    mesh: int = 32
    azimuth: int = 24
    modes: int = 6
    groups: int = 4
    angular_groups: int = 12
    segments: int = 12
    soft_nm: float = .12
    launch_nm: float = .16
    max_step: float = .16
    tolerance: float = 2e-4

BASE = Controls()
# Coarse -> fine for numerical controls. M changes the Fejer source model;
# softening and launch are sensitivity ranges, not claims about a zero limit.
STUDIES = {
    'mesh': (24, 32, 48),
    'azimuth': (24, 48, 72),
    'modes': (6, 8, 10),
    'groups': (2, 4, 6),
    'angular_groups': (8, 12, 24),
    'segments': (6, 12, 18),
    'soft_nm': (.18, .12, .08),
    'launch_nm': (.20, .16, .12),
    'max_step': (.24, .16, .08),
    'tolerance': (4e-4, 2e-4, 1e-4),
}
SENSITIVITIES = {'modes', 'soft_nm', 'launch_nm'}
# Current accuracy and optical accuracy have separate, explicitly chosen
# numerical thresholds. Floors prevent division by a symmetry-enforced zero.
LIMITS = dict(current_rel=.01, charge_rel=.01, suppression_pp=.10,
              centroid_rel=.01, centroid_floor_nm=.01,
              cov_rel=.02, axis_ratio_rel=.01,
              rms_shift_rel=.05, rms_shift_floor_nm=.001,
              flux_moment_abs=.005)

def campaign(name):
    """Pilot all controls at 5 nm pair, plus long-gap single source checks.
    Full campaign expands every independent study to both nonaxisymmetric
    maps, both gaps and all three existing laws.
    """
    if name == 'pilot':
        return {(5, 'pair', 'energy_resolved'): tuple(STUDIES),
                (80, 'single', 'energy_resolved'): ('groups', 'modes')}
    return {(g,c,l):tuple(STUDIES) for g in (5,80)
            for c in ('pair','single') for l in LAWS}

def configs(study):
    return [replace(BASE, **{study:v}) for v in STUDIES[study]]

def ident(model, c):
    return '|'.join(map(str, (*model, *asdict(c).values())))

def model_config(row):
    d = asdict(BASE)
    for k,v in d.items():
        d[k] = type(v)(row.get(k, v))
    return Controls(**d)

def expected_jobs(plan):
    return {(model,c) for model,studies in plan.items() for s in studies for c in configs(s)}

def signature():
    h=hashlib.sha256()
    paths=sorted((ROOT/'viz').rglob('*.py'))+sorted((ROOT/'viz/native').glob('*.c'))
    paths+=sorted(ARCHIVE.glob('*.csv'))+sorted(HERE.glob('ev07g-*-impacts.csv'))
    for p in paths:
        h.update(str(p.relative_to(ROOT)).encode());h.update(p.read_bytes())
    return h.hexdigest()

def footprint(points, q):
    """Flux-weighted normalized moments of the *represented cap* footprint."""
    points=np.asarray(points,float); q=np.asarray(q,float)
    if (points.ndim!=2 or points.shape[1]!=2 or len(points)!=len(q)
        or not np.isfinite(points).all() or not np.isfinite(q).all()
        or np.any(q<0) or q.sum()<=0):
        raise ValueError('invalid weighted impact points')
    w=q/q.sum()
    center=w@points
    dx=points-center
    cov=dx.T@(w[:,None]*dx)
    eig=np.linalg.eigvalsh(cov)
    if eig[0]<=0:raise ValueError('degenerate footprint')
    return dict(centroid_x_nm=float(center[0]),centroid_y_nm=float(center[1]),
                cov_xx_nm2=float(cov[0,0]),cov_xy_nm2=float(cov[0,1]),
                cov_yy_nm2=float(cov[1,1]),spot_rms_nm=float(np.sqrt(eig.sum())),
                footprint_axis_ratio=float(np.sqrt(eig[-1]/eig[0])),
                collected_na=float(q.sum()))

def read_rows(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))

def write_rows(p, rows):
    rows=list(rows)
    if not rows:return
    keys=list(dict.fromkeys(k for r in rows for k in r))
    tmp=p.with_suffix(p.suffix+'.tmp')
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys,lineterminator='\n');w.writeheader();w.writerows(rows)
    tmp.replace(p)

def archive_rows():
    """Only reuse actual EV-07G WKB moving solutions with complete cap points.
    Original baseline and sensitivity data are recorded separately by name.
    """
    pairs=[(ARCHIVE/'scan.csv', ARCHIVE/'impacts.csv'),
           (ARCHIVE/'g6.csv', HERE/'ev07g-g6-impacts.csv'),
           (ARCHIVE/'m10.csv', HERE/'ev07g-m10-impacts.csv')]
    out={}
    for scans, impacts in pairs:
        pts=read_rows(impacts)
        for r in read_rows(scans):
            if (r['method']!='moving' or r['law']!='energy_resolved'
                or r['status']!='ok' or r['source_scale']!='1'
                or r['physical_normal']!='False'):continue
            model=(int(r['gap_nm']),r['case'],r['law'])
            c=model_config(r)
            selected=[p for p in pts if (int(p['gap_nm']),p['case'],p['law'])==model
                      and p['method']=='moving' and model_config(p)==c]
            if len(selected)!=c.groups*c.angular_groups:raise ValueError('incomplete archived impact map')
            xy=[[float(p['x_nm']),float(p['y_nm'])] for p in selected]
            q=[float(p['flux_na']) for p in selected]
            moments=footprint(xy,q)
            if not np.allclose([moments['centroid_x_nm'],moments['centroid_y_nm'],
                                moments['footprint_axis_ratio']],
                               [float(r[k]) for k in ('centroid_x_nm','centroid_y_nm','footprint_axis_ratio')],
                               rtol=2e-8,atol=2e-8):
                raise ValueError('archived moment mismatch')
            if not math.isclose(moments['collected_na']/float(r['poisson_na']),
                                1-float(r['uncovered_fraction']),rel_tol=1e-8):
                raise ValueError('archived cap flux mismatch')
            r.update(asdict(c),**moments,provenance=f'EV-07G:{scans.name}',
                     run_key=ident(model,c))
            out[ident(model,c)]=r
    return out

class LaunchModel(Model):
    """Vary the geometric/classical launch offset without editing EV-07G.
    The local vacuum reference is the same surface patch potential.
    """
    def __init__(self,gap,c,native):
        super().__init__(gap,c.mesh,c.azimuth,c.modes,c.groups,c.angular_groups,
                         c.segments,c.soft_nm,native)
        self.launch=c.launch_nm
        if self.launch!=LAUNCH:
            p,_=trace(self.s,self.n,self.groups,self.segments,self.launch)
            if len(p.flight_fs_at_1v)!=self.groups:
                raise BarrierDomain('empty_trajectory_failure')
            self.empty_flight=np.repeat(p.flight_fs_at_1v,self.angular)
    def configure(self,case):
        super().configure(case)
        self.starts+=(self.launch-LAUNCH)*self.normals

def run(job):
    model,c,native_path=job;gap,case,law=model
    terminal=float(preceding()[gap,64,10,law]['terminal_v'])
    row=dict(gap_nm=gap,case=case,law=law,method='moving',**asdict(c),
             terminal_v=terminal,source_scale=1,physical_normal=False,
             run_key=ident(model,c),provenance='EV-07H:recomputed',status='not_run')
    try:
        m=LaunchModel(gap,c,Native(native_path));m.configure(case)
        # Warm-start with separately converged fixed vacuum paths. The actual
        # charged Newton trajectories and their Gauss residence weights are
        # then re-integrated until all EV-07G stationarity tests pass.
        fixed,p,empty,flux,old,h,field=m.solve(law,terminal,fixed=True,
                                               tol=c.tolerance,max_step=c.max_step)
        r,p,empty,flux,old,h,field=m.solve(law,terminal,tol=c.tolerance,
                                         max_step=c.max_step,seed=(fixed,p,flux))
        row.update(r);row.update(metrics(p,empty,flux,old,c.angular_groups,1.))
        row.update(footprint(p.impact,flux))
        row['anode_residual_v']=float(np.max(abs(field.drop(
            np.array([[0.,0.,gap],[1.,2.,gap],[5.,7.,gap]]))-field.v)))
    except (BarrierDomain,ValueError,RuntimeError,ArithmeticError) as e:
        row['status']='solver_error:'+str(e)
    print(f'EV-07H {model} {c}: {row["status"]}; I={row.get("poisson_na",float("nan")):.8g} nA',flush=True)
    return row

def number(r,k):
    v=float(r[k])
    if not math.isfinite(v):raise ValueError(f'nonfinite {k}')
    return v

def check_row(r):
    """Reject failed, missing and nonfinite solver results before comparison."""
    try:
        if r['status']!='ok':return False
        t=number(r,'tolerance');soft=number(r,'soft_nm')
        if not (t>0 and soft>0 and number(r,'poisson_na')>0 and number(r,'vacuum_na')>0
                and number(r,'charge_electrons')>0 and number(r,'vacuum_v')>0):return False
        for k in ('charge_residual','current_residual','flight_residual'):
            if not 0<=number(r,k)<t:return False
        if not 0<=number(r,'position_residual_nm')<.01*soft*t/2e-4:return False
        for k,bound in [('boundary_residual_v',1e-9),('anode_residual_v',1e-9),
                        ('flux_balance',1e-10),('uncovered_fraction',.005)]:
            if not 0<=number(r,k)<bound:return False
        if not 0<=number(r,'energy_error_v')/number(r,'vacuum_v')<=5e-5:return False
        if not math.isclose(number(r,'collected_na')/number(r,'poisson_na'),
                            1-number(r,'uncovered_fraction'),rel_tol=1e-8):return False
        for k in ('centroid_x_nm','centroid_y_nm','cov_xx_nm2','cov_xy_nm2',
                  'cov_yy_nm2','footprint_axis_ratio','spot_rms_nm','impact_rms_shift_nm',
                  'flux_m1','flux_m2'):number(r,k)
        return True
    except (KeyError,ValueError,TypeError,ZeroDivisionError):return False

def difference(a,b):
    """All comparisons are of common physical moments, not group-by-group
    coordinates (which would compare different launch points after refinement).
    """
    def val(r,k):return number(r,k)
    def rel(k):return abs(val(a,k)-val(b,k))/max(abs(val(b,k)),1e-30)
    def vec(r,ks):return np.array([val(r,k) for k in ks])
    center=('centroid_x_nm','centroid_y_nm')
    cov=('cov_xx_nm2','cov_xy_nm2','cov_xy_nm2','cov_yy_nm2')
    ca,cb=vec(a,center),vec(b,center)
    d=dict(current_rel=rel('poisson_na'),charge_rel=rel('charge_electrons'),
           suppression_pp=100*abs(val(a,'poisson_na')/val(a,'vacuum_na')-
                                 val(b,'poisson_na')/val(b,'vacuum_na')),
           centroid_delta_nm=float(np.linalg.norm(ca-cb)),
           centroid_limit_nm=max(LIMITS['centroid_floor_nm'],LIMITS['centroid_rel']*np.linalg.norm(cb)),
           cov_rel=float(np.linalg.norm(vec(a,cov)-vec(b,cov))/max(np.linalg.norm(vec(b,cov)),1e-30)),
           axis_ratio_rel=rel('footprint_axis_ratio'),
           rms_shift_delta_nm=abs(val(a,'impact_rms_shift_nm')-val(b,'impact_rms_shift_nm')),
           rms_shift_limit_nm=max(LIMITS['rms_shift_floor_nm'],LIMITS['rms_shift_rel']*abs(val(b,'impact_rms_shift_nm'))),
           flux_moment_abs=max(abs(val(a,k)-val(b,k)) for k in ('flux_m1','flux_m2')))
    d['current_pass']=d['current_rel']<=LIMITS['current_rel']
    d['charge_pass']=d['charge_rel']<=LIMITS['charge_rel'] and d['suppression_pp']<=LIMITS['suppression_pp']
    d['optics_pass']=(d['centroid_delta_nm']<=d['centroid_limit_nm'] and d['cov_rel']<=LIMITS['cov_rel']
                      and d['axis_ratio_rel']<=LIMITS['axis_ratio_rel']
                      and d['rms_shift_delta_nm']<=d['rms_shift_limit_nm']
                      and d['flux_moment_abs']<=LIMITS['flux_moment_abs'])
    # Largest normalized component identifies the limiting observable.
    d['current_score']=d['current_rel']/LIMITS['current_rel']
    d['charge_score']=max(d['charge_rel']/LIMITS['charge_rel'],d['suppression_pp']/LIMITS['suppression_pp'])
    d['optics_score']=max(d['centroid_delta_nm']/d['centroid_limit_nm'],d['cov_rel']/LIMITS['cov_rel'],
                          d['axis_ratio_rel']/LIMITS['axis_ratio_rel'],
                          d['rms_shift_delta_nm']/d['rms_shift_limit_nm'],d['flux_moment_abs']/LIMITS['flux_moment_abs'])
    return d

def analyze(plan,rows):
    studies=[];edges=[]
    for model,names in plan.items():
        for name in names:
            cc=configs(name);rr=[rows.get(ident(model,c)) for c in cc]
            valid=[r is not None and check_row(r) for r in rr]
            base=dict(gap_nm=model[0],case=model[1],law=model[2],study=name,
                      kind='source_sensitivity' if name in SENSITIVITIES else 'numerical',
                      levels=';'.join(str(getattr(c,name)) for c in cc),
                      resolved=sum(valid),attempted=sum(r is not None for r in rr),expected=len(cc))
            item=dict(base,status='incomplete',current_status='incomplete',
                      charge_status='incomplete',optics_status='incomplete')
            ds=[]
            for j in range(len(rr)-1):
                if valid[j] and valid[j+1]:
                    d=difference(rr[j],rr[j+1]);ds.append(d)
                    edges.append(dict(base,from_level=getattr(cc[j],name),to_level=getattr(cc[j+1],name),**d))
            if all(valid):
                for metric in ('current','charge','optics'):
                    # Numerical: the last transition must meet the criterion
                    # and either both transitions pass or normalized error
                    # contracts. Source sensitivity: BOTH intervals must pass.
                    a,b=[d[metric+'_score'] for d in ds]
                    ok=b<=1 and (a<=1 or (name not in SENSITIVITIES and b<a))
                    item[metric+'_status']='pass' if ok else 'fail'
                    item[metric+'_fine_score']=b
                item['status']='pass' if all(item[k+'_status']=='pass' for k in ('current','charge','optics')) else 'fail'
            elif item['attempted']==len(cc):item['status']='invalid'
            studies.append(item)
    return studies,edges

def export(out,plan,rows,sig):
    raw=sorted(rows.values(),key=lambda r:r['run_key'])
    write_rows(out/'raw.csv',raw)
    studies,edges=analyze(plan,rows)
    write_rows(out/'studies.csv',studies);write_rows(out/'transitions.csv',edges)
    expected=expected_jobs(plan)
    report=dict(status='pass' if all(s['status']=='pass' for s in studies) else
                ('incomplete' if any(s['status']=='incomplete' for s in studies) else 'fail'),
                solver_input_sha256=sig,expected_configurations=len(expected),
                saved_configurations=len(rows),valid_configurations=sum(check_row(r) for r in raw),
                expected_studies=len(studies),complete_studies=sum(s['resolved']==s['expected'] for s in studies),
                limits=LIMITS,counts={k:{v:sum(s[k]==v for s in studies) for v in ('pass','fail','incomplete','invalid')}
                                     for k in ('status','current_status','charge_status','optics_status')})
    tmp=out/'acceptance.json.tmp';tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(out/'acceptance.json')
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign',choices=('pilot','full'),default='pilot')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--output',type=Path,default=Path('build/ev07h'))
    p.add_argument('--no-archive',action='store_true',help='recompute all configurations')
    p.add_argument('--retry-failed',action='store_true')
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    plan=campaign(a.campaign);expected=expected_jobs(plan);sig=signature()
    manifest=dict(signature=sig,campaign=a.campaign,use_archive=not a.no_archive)
    mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:
        p.error('checkpoint inputs/campaign differ; choose a fresh --output directory')
    mp.write_text(json.dumps(manifest,indent=2)+'\n')
    keys={ident(m,c) for m,c in expected}
    rows={} if a.no_archive else {k:r for k,r in archive_rows().items() if k in keys}
    if (out/'raw.csv').exists():
        for r in read_rows(out/'raw.csv'):
            if r['run_key'] not in keys:raise ValueError('unexpected checkpoint row')
            rows[r['run_key']]=r
    if a.retry_failed:rows={k:r for k,r in rows.items() if check_row(r)}
    native=build(out/'poisson-fourier.so')
    jobs=[(m,c,str(native)) for m,c in sorted(expected,key=lambda t:(t[0],ident(*t)))
          if ident(m,c) not in rows]
    print(f'EV-07H {a.campaign}: {len(rows)} existing, {len(jobs)} to compute',flush=True)
    def record(r):
        rows[r['run_key']]=r;export(out,plan,rows,sig)
    export(out,plan,rows,sig)
    if a.workers==1:
        for j in jobs:record(run(j))
    elif jobs:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for future in as_completed([pool.submit(run,j) for j in jobs]):record(future.result())
    print(json.dumps(export(out,plan,rows,sig),indent=2))
if __name__=='__main__':main()
