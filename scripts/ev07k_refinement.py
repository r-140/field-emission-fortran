"""Two additional 12-trajectory-per-sector EV-07K controls at 5 nm."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07k import (METHODS,config,signature,key,ident,run,archived,export,atomic_json,build)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path('build/ev07k-refinement'))
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    model=(5,'pair','energy_resolved');c=config(12)
    expected={key(model,c,m):(model,c,m) for m in METHODS}
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    manifest=dict(signature=signature(),campaign='refinement')
    mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:p.error('checkpoint inputs differ')
    atomic_json(mp,manifest)
    records=archived({ident(model,c):(model,c)})
    for m in METHODS:
        path=out/(m+'.json')
        if path.exists():
            r=json.loads(path.read_text())
            if r['row']['run_key']!=key(model,c,m):raise ValueError('bad checkpoint')
            records[r['row']['run_key']]=r
    native=build(out/'poisson-fourier.so')
    export(out,records,expected)
    jobs=[v for k,v in expected.items() if k not in records]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for fut in as_completed([pool.submit(run,(*v,str(native))) for v in jobs]):
            r=fut.result();atomic_json(out/(r['row']['quadrature']+'.json'),r)
            records[r['row']['run_key']]=r;export(out,records,expected)
    print((out/'summary.json').read_text())
if __name__=='__main__':main()
