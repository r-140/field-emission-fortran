"""Target the full EV-07J coupled source study for the 5 nm pair WKB case."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
from ev07j import studies,ident,signature,run,verify,export,atomic_json,build

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pilot',type=Path,default=Path('build/ev07j-pilot'))
    p.add_argument('--output',type=Path,default=Path('build/ev07j-coupled'))
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    plan=[s for s in studies('full') if s[0]==(5,'pair','energy_resolved') and s[1]=='coupled_source']
    expected={ident(model,c):(model,c) for model,_,_,cc in plan for c in cc}
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    cp=out/'records';cp.mkdir(exist_ok=True)
    sig=signature()
    if json.loads((a.pilot/'manifest.json').read_text())!=dict(signature=sig,campaign='pilot'):
        p.error('pilot fingerprint differs')
    def filename(k):return hashlib.sha256(k.encode()).hexdigest()+'.json'
    coarse=next(iter(expected));r=json.loads((a.pilot/'records'/filename(coarse)).read_text())
    if not verify(r['row'],r['points'],r['history']):p.error('invalid pilot coarse reference')
    r['row']['provenance']='EV-07J:pilot'
    records={coarse:r}
    manifest=dict(signature=sig,campaign='coupled_5nm_pair',coarse_record_sha256=hashlib.sha256(
        (a.pilot/'records'/filename(coarse)).read_bytes()).hexdigest())
    mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:p.error('checkpoint inputs differ')
    atomic_json(mp,manifest)
    for f in cp.glob('*.json'):
        r=json.loads(f.read_text());k=r['row']['run_key']
        if k not in expected or k in records or f.name!=filename(k):raise ValueError('unexpected checkpoint')
        records[k]=r
    native=build(out/'poisson-fourier.so')
    export(out,plan,records,expected)
    pending=[v for k,v in expected.items() if k not in records]
    print('EV-07J coupled',len(pending),'new runs',flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for fut in as_completed([pool.submit(run,(*v,str(native))) for v in pending]):
            r=fut.result();k=r['row']['run_key'];atomic_json(cp/filename(k),r)
            records[k]=r;export(out,plan,records,expected)
    print((out/'summary.json').read_text(),flush=True)
if __name__=='__main__':main()
