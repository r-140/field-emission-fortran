"""Targeted 5 nm pair WKB refinement after the EV-07I pilot.

Run two 12-group references and independently recheck angular-group and
meridional-mesh effects using the 8-group adaptive baseline.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07i import run,key,valid,signature,build
from ev07h import read_rows,write_rows

def configurations():
    m=(5,'pair','energy_resolved')
    return {(*m,'weighted',12,32,12),(*m,'adaptive',12,32,12),
            (*m,'adaptive',8,32,8),(*m,'adaptive',8,32,24),
            (*m,'adaptive',8,24,12),(*m,'adaptive',8,48,12)}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--output',type=Path,default=Path('build/ev07i-refinement'))
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    expected=configurations()
    manifest=dict(signature=signature(),campaign='targeted_refinement')
    mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:p.error('checkpoint inputs differ')
    mp.write_text(json.dumps(manifest,indent=2)+'\n')
    rows={};points={};hist={}
    if (out/'raw.csv').exists():
        for r in read_rows(out/'raw.csv'):
            if key(r) not in expected:raise ValueError('unexpected checkpoint row')
            rows[key(r)]=r
    for name,d in [('impacts.csv',points),('history.csv',hist)]:
        if (out/name).exists():
            for r in read_rows(out/name):d.setdefault(key(r),[]).append(r)
    native=build(out/'poisson-fourier.so')
    def export():
        write_rows(out/'raw.csv',sorted(rows.values(),key=key))
        write_rows(out/'impacts.csv',[r for k in sorted(points) for r in points[k]])
        write_rows(out/'history.csv',[r for k in sorted(hist) for r in hist[k]])
        complete=sum(k in rows and valid(rows[k]) for k in expected)
        report=dict(expected_new=len(expected),attempted=len(rows),valid_new=complete,
                    status='complete' if complete==len(expected) else 'incomplete_or_invalid')
        tmp=out/'summary.json.tmp';tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(out/'summary.json')
    def record(data):
        r,pp,hh=data;k=key(r);rows[k]=r;points[k]=pp;hist[k]=hh;export()
    jobs=[(*k,str(native)) for k in sorted(expected) if k not in rows]
    print('EV-07I refinement',len(jobs),'new stationary configurations',flush=True)
    export()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for f in as_completed([pool.submit(run,j) for j in jobs]):record(f.result())
    print((out/'summary.json').read_text())
if __name__=='__main__':main()
