"""EV-07L: separate and coupled refinement of the EV-07K moment source."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, replace
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from ev05_curve import LAWS
from ev06d import preceding
from ev07g import build
from ev07h import BASE, model_config, ident, difference, read_rows, write_rows, LIMITS
from ev07j import verify, atomic_json, tail_rows
from ev07k import run, key, METHODS

ROOT = Path(__file__).resolve().parents[1]
PRIMARY = (5, 'pair', 'energy_resolved')
LONG = (80, 'single', 'energy_resolved')


def config(g, k=24, a=None):
    """Fixed M, mesh, regularization and integration controls."""
    return replace(BASE, groups=g, azimuth=k, angular_groups=k if a is None else a)


def studies(campaign):
    """Three-level studies; same physics at each level, separate controls."""
    if campaign not in ('pilot', 'refinement', 'full'):
        raise ValueError(campaign)
    if campaign == 'pilot':
        models = [PRIMARY]
        methods = ('moment',)
    elif campaign == 'refinement':
        return [(PRIMARY, 'coupled_finer', 'moment',
                 [config(g,k) for g,k in ((6,36),(8,48),(12,72))]),
                (LONG, 'long_gap_finer', 'moment', [config(g,24,12) for g in (6,8,12)])]
    else:
        models = [(g,c,l) for g in (5,80)
                  for c in ('pair','single') for l in LAWS]
        methods = METHODS
    plan = []
    for model in models:
        for method in methods:
            plan += [
                (model, 'meridian_unmerged', method, [config(g) for g in (4,6,8)]),
                (model, 'azimuth_unmerged', method, [config(4,k) for k in (24,36,48)]),
                (model, 'coupled_unmerged', method, [config(g,k) for g,k in ((4,24),(6,36),(8,48))]),
                (model, 'merged_meridian', method, [config(g,24,12) for g in (4,6,8)]),
            ]
    if campaign == 'pilot':
        plan.append((LONG,'long_gap_merged', 'moment', [config(g,24,12) for g in (4,6,8)]))
    return plan


def expected_jobs(plan):
    return {key(model,c,method):(model,c,method)
            for model,_,method,cc in plan for c in cc}


def record_key(model,c,method):
    return ident(model,c) if method == 'adaptive' else key(model,c,method)


def valid_record(record, model, c, method):
    """Check all independent controls, physical source and archived moments."""
    if record is None:
        return False
    r, p, h = record['row'], record['points'], record['history']
    try:
        # Refuse default-filled/omitted controls and mislabeled point data.
        for item in [r, *p, *h]:
            if (not set(asdict(c)) <= item.keys() or model_config(item) != c
                    or (int(item['gap_nm']), item['case'], item['law']) != model
                    or item['quadrature'] != method
                    or item['run_key'] != record_key(model,c,method)):
                return False
        if (str(r['source_scale']) not in ('1','1.0') or str(r['physical_normal']) != 'False'
                or r['method'] != 'moving'):
            return False
        v = float(preceding()[model[0],64,10,model[2]]['terminal_v'])
        if not math.isclose(float(r['terminal_v']), v, rel_tol=1e-12):
            return False
        if not verify(r,p,h):
            return False
        # Independently integrate represented steady flight charge Q=sum I*t/e.
        from ev07g import NA_FS_TO_ELECTRONS
        q = math.fsum(float(x['flux_na'])*float(x['flight_fs'])*NA_FS_TO_ELECTRONS for x in p)
        if not math.isclose(q,float(r['charge_electrons']),rel_tol=float(c.tolerance)*2):
            return False
        if method in METHODS:
            if int(r['blocks']) != c.groups//2:
                return False
            if any(not 0 <= float(r[f'moment_residual_{d}']) <= 1e-10 for d in range(4)):
                return False
        return True
    except (ValueError,TypeError,KeyError,OverflowError,ArithmeticError):
        return False


def archived(expected, folders):
    """Reuse complete records only; repeated archive rows must agree."""
    result = {}
    for folder in folders:
        raw = read_rows(folder/'raw.csv')
        points = read_rows(folder/'impacts.csv')
        hist = read_rows(folder/'history.csv')
        for r in raw:
            k = r['run_key']
            if k not in expected:
                continue
            rec = dict(row=r,points=[p for p in points if p['run_key']==k],
                       history=[h for h in hist if h['run_key']==k])
            if not valid_record(rec,*expected[k]):
                raise ValueError('invalid archived record '+k)
            if k in result:
                old = result[k]
                if (old['points']!=rec['points'] or old['history']!=rec['history']
                        or any(old['row'].get(f)!=r.get(f) for f in
                               ('poisson_na','charge_electrons','cov_xx_nm2','cov_xy_nm2','cov_yy_nm2'))):
                    raise ValueError('conflicting archived record '+k)
                continue
            r = dict(r,provenance='archive:'+str(folder.relative_to(ROOT)))
            result[k] = dict(rec,row=r)
    return result


def controls_for_comparison(expected):
    """Earlier adaptive and merged source records at exactly matching controls."""
    controls = {}
    for model,c,method in expected.values():
        controls[ident(model,c)] = (model,c,'adaptive')
        for a in (12,c.angular_groups):
            if c.azimuth%a == 0:
                d = replace(c,angular_groups=a)
                for q in METHODS:
                    t = key(model,d,q)
                    if t not in expected:
                        controls[t]=(model,d,q)
    return controls


def analyze(plan, records):
    report=[]; edges=[]
    for model, name, method, cc in plan:
        keys=[key(model,c,method) for c in cc]
        rr=[records.get(k) for k in keys]
        ok=[valid_record(r,model,c,method) for r,c in zip(rr,cc)]
        row=dict(gap_nm=model[0],case=model[1],law=model[2],study=name,quadrature=method,
                 levels=';'.join(f'G{c.groups}/K{c.azimuth}/A{c.angular_groups}/M{c.modes}' for c in cc),
                 expected=3,attempted=sum(r is not None for r in rr),resolved=sum(ok),
                 status='incomplete',current_status='incomplete',charge_status='incomplete',optics_status='incomplete')
        ds=[]
        for i in range(2):
            if ok[i] and ok[i+1]:
                d=difference(rr[i]['row'],rr[i+1]['row']); ds.append(d)
                edges.append(dict(gap_nm=model[0],case=model[1],law=model[2],study=name,quadrature=method,
                                  from_key=keys[i],to_key=keys[i+1],**d))
        if all(ok):
            for m in ('current','charge','optics'):
                a,b=[d[m+'_score'] for d in ds]
                row[m+'_status']='pass' if b<=1 and (a<=1 or b<a) else 'fail'
                row[m+'_fine_score']=b
            row['status']='pass' if all(row[m+'_status']=='pass' for m in ('current','charge','optics')) else 'fail'
        elif row['attempted']==3:
            row['status']='invalid'
        report.append(row)
    return report,edges


def comparisons(expected, records):
    result=[]
    for k,(model,c,method) in expected.items():
        right=records.get(k)
        if not valid_record(right,model,c,method):
            continue
        tests=[('adaptive_equal_budget',c,'adaptive')]
        if c.angular_groups==c.azimuth and c.azimuth%12==0 and c.angular_groups!=12:
            tests.append(('merged_vs_unmerged',replace(c,angular_groups=12),method))
        other = METHODS[1-METHODS.index(method)]
        tests.append(('moment_method',c,other))
        for name,d,q in tests:
            ref=record_key(model,d,q); left=records.get(ref)
            if valid_record(left,model,d,q):
                result.append(dict(comparison=name,gap_nm=model[0],case=model[1],law=model[2],
                    from_key=ref,to_key=k,**difference(left['row'],right['row'])))
    return result


def all_tail_rows(record):
    rows=tail_rows(record)
    if not rows or record['row']['quadrature'] not in METHODS:
        return rows
    # A two-node quadrature's outermost block contains BOTH node rows;
    # accumulate their covariance around the full-beam centroid.
    r=record['row']; p=record['points']
    q=np.array([float(x['flux_na']) for x in p]); w=q/q.sum()
    xy=np.array([[float(x['x_nm']),float(x['y_nm'])] for x in p])
    dx=xy-w@xy
    mask=np.array([int(x['group'])>=int(r['groups'])-2 for x in p])
    terms=w[:,None,None]*dx[:,:,None]*dx[:,None,:]
    cov=terms[mask].sum(axis=0); f=float(w[mask].sum())
    share=float(np.trace(cov)/np.trace(terms.sum(axis=0)))
    rows.append(dict(run_key=r['run_key'],tail='outermost_two_node_block',
                     flux_fraction=f,trace_fraction=share,leverage=share/f if f else 0.,
                     cov_xx_nm2=cov[0,0],cov_xy_nm2=cov[0,1],cov_yy_nm2=cov[1,1]))
    return rows


def signature():
    h=hashlib.sha256()
    paths=sorted((ROOT/'viz').rglob('*.py'))+sorted((ROOT/'viz/native').glob('*.c'))
    paths+=[ROOT/'experiments/ev06/nanogap.csv']
    for name in ('ev07j','ev07k'):
        paths+=sorted((ROOT/'experiments'/name).rglob('*.csv'))
    for p in paths:
        h.update(str(p.relative_to(ROOT)).encode());h.update(p.read_bytes())
    return h.hexdigest()


def export(out,plan,expected,records):
    report,edges=analyze(plan,records)
    items=[records[k] for k in sorted(records)]
    for name,rows in (
        ('raw.csv',[r['row'] for r in items]),('impacts.csv',[p for r in items for p in r['points']]),
        ('history.csv',[p for r in items for p in r['history']]),
        ('tail.csv',[p for r in items for p in all_tail_rows(r)]),
        ('studies.csv',report),('transitions.csv',edges),('comparisons.csv',comparisons(expected,records))):
        write_rows(out/name,rows)
    summary=dict(expected=len(expected),attempted=sum(k in records for k in expected),
                 valid=sum(valid_record(records.get(k),*v) for k,v in expected.items()),
                 recomputed=sum(k in records and not str(records[k]['row']['provenance']).startswith('archive:') for k in expected),
                 archived_targets=sum(k in records and str(records[k]['row']['provenance']).startswith('archive:') for k in expected),
                 control_records=len(set(records)-set(expected)),limits=LIMITS,
                 status_counts={s:sum(r['status']==s for r in report) for s in ('pass','fail','invalid','incomplete')})
    atomic_json(out/'summary.json',summary)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign',choices=('pilot','refinement','full'),default='pilot')
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--output',type=Path,default=Path('build/ev07l-pilot'))
    p.add_argument('--no-archive',action='store_true',help='recompute all target records')
    p.add_argument('--retry-failed',action='store_true')
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    cp=out/'records';cp.mkdir(exist_ok=True)
    plan=studies(a.campaign);expected=expected_jobs(plan)
    controls=controls_for_comparison(expected)
    archive=ROOT/'experiments'
    folders=(archive/'ev07k',archive/'ev07k/refinement',archive/'ev07j',archive/'ev07j/coupled')
    records=archived(controls if a.no_archive else dict(expected,**controls),folders)
    manifest=dict(signature=signature(),campaign=a.campaign,use_archive=not a.no_archive)
    mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:p.error('checkpoint inputs differ')
    atomic_json(mp,manifest)
    def dest(k):return cp/(hashlib.sha256(k.encode()).hexdigest()+'.json')
    for f in cp.glob('*.json'):
        r=json.loads(f.read_text());k=r['row']['run_key']
        if k not in expected or f!=dest(k):raise ValueError('unexpected checkpoint')
        if a.retry_failed and not valid_record(r,*expected[k]):continue
        records[k]=r
    native=build(out/'poisson-fourier.so')
    export(out,plan,expected,records)
    pending=sorted((v for k,v in expected.items() if k not in records),
                   key=lambda j:(j[0][0],j[1].groups*j[1].angular_groups),reverse=True)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for fut in as_completed([pool.submit(run,(*v,str(native))) for v in pending]):
            r=fut.result();k=r['row']['run_key']
            r['row']['provenance']='EV-07L:recomputed'
            if r['row']['status']=='ok' and not valid_record(r,*expected[k]):
                r['row']['status']='invalid_ev07l_record'
            atomic_json(dest(k),r);records[k]=r
            export(out,plan,expected,records)
    print((out/'summary.json').read_text())


if __name__=='__main__':main()
