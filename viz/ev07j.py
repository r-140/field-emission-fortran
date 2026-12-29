"""EV-07J: independent and coupled angular/meridional source refinement.

Extend the EV-07I adaptive source without changing the existing solver.
A configuration is identified by *all* controls (including K and M).
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, replace
import hashlib
import json
import math
from pathlib import Path
import numpy as np

from ev04_barrier import BarrierDomain
from ev05_curve import LAWS
from ev06d import preceding
from ev07g import Native, build
from ev07h import BASE, Controls, ident, model_config, footprint, difference, read_rows, write_rows
from ev07i import WeightedModel, valid

ROOT=Path(__file__).resolve().parents[1]
ARCHIVE=ROOT/'experiments/ev07i'
# Fixed geometric cut (nm of meridian arc from apex); not a material
# parameter nor an assertion that all points beyond it are weak emitters.
TAIL_CUTS=(3.,5.,8.)

def config(g=8,k=24,a=12,m=6):
    return replace(BASE,groups=g,azimuth=k,angular_groups=a,modes=m)

def studies(campaign):
    """Separate K, angular grouping, M, and meridional refinement.

    Coupled refinement is not a substitute for the independent controls.
    For M, both intervals must pass: the Fejer density model changes.
    """
    primary=(5,'pair','energy_resolved')
    long=(80,'single','energy_resolved')
    models=[primary] if campaign=='pilot' else [(g,c,l) for g in (5,80)
                                                for c in ('pair','single') for l in LAWS]
    result=[]
    for model in models:
        result.extend([
          (model,'surface_azimuth','numerical',[config(k=k) for k in (24,48,72)]),
          (model,'unmerged_azimuth','coupled_numerical',[config(g=4,k=k,a=k) for k in (24,48,72)]),
          (model,'charge_harmonics','source_sensitivity',[config(g=4,k=24,a=24,m=m) for m in (6,8,10)]),
          (model,'angular_only_K72','numerical',[config(g=4,k=72,a=a) for a in (12,24,72)]),
        ])
        if campaign!='pilot':
            result.extend([
              (model,'group_refinement','numerical',[config(g=g) for g in (6,8,12)]),
              (model,'coupled_source','source_sensitivity',[config(g=g,k=k,a=k,m=m)
                                                    for g,k,m in ((4,24,6),(6,48,8),(8,72,10))]),
            ])
    if campaign=='pilot':
        result.append((long,'long_gap_groups','numerical',[config(g=g) for g in (6,8,12)]))
    return result

def signature():
    h=hashlib.sha256()
    paths=sorted((ROOT/'viz').rglob('*.py'))+sorted((ROOT/'viz/native').glob('*.c'))
    paths+=[ROOT/'experiments/ev06/nanogap.csv']
    paths+=sorted(ARCHIVE.glob('*.csv'))+sorted((ARCHIVE/'refinement').glob('*.csv'))
    for p in paths:
        h.update(str(p.relative_to(ROOT)).encode());h.update(p.read_bytes())
    return h.hexdigest()

def point_meta(model,c):
    return dict(gap_nm=model[0],case=model[1],law=model[2],quadrature='adaptive',
                **asdict(c),run_key=ident(model,c))

def verify(row,points,history):
    """Confirm complete stationary records and independently reconstruct moments."""
    if not valid(row):return False
    try:
        c=model_config(row)
        if len(points)!=c.groups*c.angular_groups or len(history)!=int(row['iterations']):return False
        if {(int(p['group']),int(p['sector'])) for p in points}!={
             (g,a) for g in range(c.groups) for a in range(c.angular_groups)}:return False
        if any(p['run_key']!=row['run_key'] for p in points+history):return False
        if [int(h['iteration']) for h in history]!=list(range(1,int(row['iterations'])+1)):return False
        q=np.array([float(p['flux_na']) for p in points])
        xy=[[float(p['x_nm']),float(p['y_nm'])] for p in points]
        moments=footprint(xy,q)
        if not all(math.isclose(v,float(row[k]),rel_tol=1e-8,abs_tol=1e-8) for k,v in moments.items()):
            return False
        if c.azimuth==c.angular_groups and any(float(row[f'flux_m{i}_error'])>1e-10 for i in (1,2)):
            return False
        return True
    except (ValueError,TypeError,KeyError,OverflowError):return False

def run(job):
    model,c,path=job
    gap,case,law=model
    terminal=float(preceding()[gap,64,10,law]['terminal_v'])
    meta=point_meta(model,c)
    row=dict(meta,method='moving',terminal_v=terminal,source_scale=1,physical_normal=False,
             status='not_run',provenance='EV-07J:recomputed')
    points=[];hist=[]
    try:
        m=WeightedModel(gap,c,Native(path),'adaptive');m.case=case
        r,p,n,matched,h=m.moving(law,terminal,c,verbose=True);row.update(r)
        for i in range(len(n.flux)):
            points.append(dict(meta,group=i//c.angular_groups,sector=i%c.angular_groups,
                s_nm=n.s[i],angle_rad=n.angle[i],surface_x_nm=n.surface[i,0],
                surface_y_nm=n.surface[i,1],surface_z_nm=n.surface[i,2],flux_na=n.flux[i],
                x_nm=p.impact[i,0],y_nm=p.impact[i,1],matched_x_nm=matched.impact[i,0],
                matched_y_nm=matched.impact[i,1],flight_fs=p.flight[i]))
        for it,I,qe,ie,pos,te,lp in h:
            hist.append(dict(meta,iteration=it,current_na=I,charge_residual=qe,current_residual=ie,
                             position_residual_nm=pos,flight_residual=te,launch_residual_nm=lp))
        if not verify(row,points,hist):row['status']='invalid_stationary_record'
    except (BarrierDomain,ValueError,ArithmeticError,RuntimeError,np.linalg.LinAlgError) as e:
        row['status']='solver_error:'+str(e)
    print('EV-07J',row['run_key'],row['status'],row.get('poisson_na'),flush=True)
    return dict(row=row,points=points,history=hist)

def archived(expected):
    """EV-07I point records omit K/M: only import their known fixed controls.

    Require matching source physics, complete point/history data, and
    compare reconstructed moments. Archives are labeled, not new runs.
    """
    result={}
    for folder in (ARCHIVE,ARCHIVE/'refinement'):
        raw=read_rows(folder/'raw.csv');pp=read_rows(folder/'impacts.csv');hh=read_rows(folder/'history.csv')
        from ev07i import key as old_key
        for r in raw:
            if r['quadrature']!='adaptive' or not valid(r):continue
            c=model_config(r);model=(int(r['gap_nm']),r['case'],r['law'])
            k=ident(model,c)
            if k not in expected:continue
            if (c.azimuth,c.modes,c.segments,c.soft_nm,c.launch_nm,c.max_step,c.tolerance)!=(
                    24,6,12,.12,.16,.16,2e-4):raise ValueError('incompatible EV-07I archive controls')
            if r['source_scale']!='1' or r['physical_normal']!='False' or r['method']!='moving':
                raise ValueError('incompatible EV-07I source')
            if not math.isclose(float(r['terminal_v']),float(preceding()[model[0],64,10,model[2]]['terminal_v'])):
                raise ValueError('archive operating point mismatch')
            meta=point_meta(model,c)
            points=[dict(p,**meta) for p in pp if old_key(p)==old_key(r)]
            hist=[dict(h,**meta) for h in hh if old_key(h)==old_key(r)]
            row=dict(r,**meta,provenance='EV-07I:'+str(folder.relative_to(ROOT)))
            if not verify(row,points,hist):raise ValueError('invalid EV-07I archive '+k)
            if k in result:raise ValueError('duplicate archived configuration '+k)
            result[k]=dict(row=row,points=points,history=hist)
    return result

def tail_rows(record):
    """Additive second moment about the FULL flux-weighted centroid.

    A tail's trace-covariance share is not the covariance of a cropped
    distribution. This diagnoses represented groups, not subcell variance.
    """
    row=record['row'];points=record['points']
    if not verify(row,points,record['history']):return []
    q=np.array([float(p['flux_na']) for p in points]);w=q/q.sum()
    s=np.array([float(p['s_nm']) for p in points])
    xy=np.array([[float(p['x_nm']),float(p['y_nm'])] for p in points])
    dx=xy-w@xy
    # Integrated contribution of a subset of current to the covariance
    # tensor and its trace, using the common full-beam centroid.
    terms=w[:,None,None]*dx[:,:,None]*dx[:,None,:]
    total=terms.sum(axis=0);trace=float(np.trace(total))
    masks=[(f's_ge_{cut:g}_nm',s>=cut) for cut in TAIL_CUTS]
    masks.append(('outermost_group',np.array([int(p['group']) for p in points])==int(row['groups'])-1))
    out=[]
    for name,mask in masks:
        f=float(w[mask].sum());t=terms[mask].sum(axis=0);share=float(np.trace(t)/trace)
        out.append(dict(run_key=row['run_key'],tail=name,flux_fraction=f,trace_fraction=share,
                        leverage=share/f if f>0 else 0.,cov_xx_nm2=t[0,0],cov_xy_nm2=t[0,1],cov_yy_nm2=t[1,1]))
    return out

def analyze(plan,records):
    report=[];edges=[]
    for model,name,kind,cc in plan:
        keys=[ident(model,c) for c in cc];rr=[records.get(k) for k in keys]
        ok=[r is not None and verify(r['row'],r['points'],r['history']) for r in rr]
        item=dict(gap_nm=model[0],case=model[1],law=model[2],study=name,kind=kind,
                  levels=';'.join(f'g{c.groups}/K{c.azimuth}/A{c.angular_groups}/M{c.modes}' for c in cc),
                  expected=len(cc),attempted=sum(r is not None for r in rr),resolved=sum(ok),
                  status='incomplete',current_status='incomplete',charge_status='incomplete',optics_status='incomplete')
        ds=[]
        for i in range(len(cc)-1):
            if ok[i] and ok[i+1]:
                d=difference(rr[i]['row'],rr[i+1]['row']);ds.append(d)
                edges.append(dict(gap_nm=model[0],case=model[1],law=model[2],study=name,
                                  from_key=keys[i],to_key=keys[i+1],**d))
        if all(ok):
            for metric in ('current','charge','optics'):
                a,b=[d[metric+'_score'] for d in ds]
                passed=b<=1 and (a<=1 or (kind!='source_sensitivity' and b<a))
                item[metric+'_status']='pass' if passed else 'fail';item[metric+'_fine_score']=b
            item['status']='pass' if all(item[m+'_status']=='pass' for m in ('current','charge','optics')) else 'fail'
        elif item['attempted']==len(cc):item['status']='invalid'
        report.append(item)
    return report,edges

def atomic_json(path,obj):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');tmp.replace(path)

def export(out,plan,records,expected):
    ordered=[records[k] for k in sorted(records)]
    for name,items in [('raw.csv',[r['row'] for r in ordered]),
                       ('impacts.csv',[p for r in ordered for p in r['points']]),
                       ('history.csv',[h for r in ordered for h in r['history']]),
                       ('tail.csv',[p for r in ordered for p in tail_rows(r)])]:
        write_rows(out/name,items)
    report,edges=analyze(plan,records)
    write_rows(out/'studies.csv',report);write_rows(out/'transitions.csv',edges)
    atomic_json(out/'summary.json',dict(expected=len(expected),attempted=len(records),
        valid=sum(verify(r['row'],r['points'],r['history']) for r in ordered),
        archive=sum(r['row']['provenance'].startswith('EV-07I:') for r in ordered),
        studies={s:sum(r['status']==s for r in report) for s in ('pass','fail','invalid','incomplete')},
        status='complete' if all(r['status'] in ('pass','fail') for r in report) else 'incomplete_or_invalid'))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign',choices=('pilot','full'),default='pilot')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--output',type=Path,default=Path('build/ev07j-pilot'))
    p.add_argument('--retry-failed',action='store_true')
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    cp=out/'records';cp.mkdir(exist_ok=True)
    plan=studies(a.campaign);expected={ident(model,c):(model,c) for model,_,_,cc in plan for c in cc}
    manifest=dict(signature=signature(),campaign=a.campaign)
    mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:p.error('checkpoint inputs differ; use fresh output')
    atomic_json(mp,manifest)
    records=archived(expected)
    def dest(k):return cp/(hashlib.sha256(k.encode()).hexdigest()+'.json')
    for f in cp.glob('*.json'):
        r=json.loads(f.read_text());k=r['row']['run_key']
        if k not in expected or f!=dest(k) or k in records:raise ValueError('unexpected checkpoint '+str(f))
        if a.retry_failed and not verify(r['row'],r['points'],r['history']):continue
        records[k]=r
    native=build(out/'poisson-fourier.so')
    export(out,plan,records,expected)
    # Start expensive long-gap runs early; others sorted by decreasing node count.
    pending=sorted((v for k,v in expected.items() if k not in records),
                   key=lambda j:(j[0][0],j[1].groups*j[1].angular_groups),reverse=True)
    print('EV-07J',a.campaign,len(pending),'new runs',flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for fut in as_completed([pool.submit(run,(*j,str(native))) for j in pending]):
            r=fut.result();k=r['row']['run_key'];atomic_json(dest(k),r);records[k]=r
            export(out,plan,records,expected)
    print((out/'summary.json').read_text(),flush=True)
if __name__=='__main__':main()
