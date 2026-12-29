"""Re-use matched EV-06A planar predictions to screen MV-07 coincidences.

No new transport solve or extrapolation; use only the common resolved grid.
"""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def audit(path):
    paired=defaultdict(dict)
    with path.open(newline='') as f:
        for r in csv.DictReader(f):
            if r['law'] not in ('fn','planar_mg'):continue
            k=tuple(r[x] for x in ('material','phi_ev','gap_nm','field_v_nm','voltage_v'))
            if r['law'] in paired[k]:raise ValueError('duplicate law at matched point')
            paired[k][r['law']]=r
    out=[]
    by=defaultdict(list)
    for k,p in paired.items():
        if set(p)!= {'fn','planar_mg'}:raise ValueError('missing matched law')
        # All logs describe current density at the same field, gap and bias.
        # G=log(J_L,FN/J_P,MG); fixed-field barrier term plus
        # the same-law vacuum term identifies possible cancellation.
        lf,pf=(float(p['fn'][s]) for s in ('log_laplace','log_poisson'))
        lm,pm=(float(p['planar_mg'][s]) for s in ('log_laplace','log_poisson'))
        if not all(map(math.isfinite,(lf,pf,lm,pm))):raise ValueError('nonfinite matched row')
        g=lf-pm;deviation=abs(math.expm1(g))
        by[k[0]].append((k,g,deviation,lf-lm,lm-pm,lf-pf,pf-pm))
    for material,rows in sorted(by.items()):
        best=min(rows,key=lambda x:x[2]);k,g,err,d1,d2,e1,e2=best
        out.append(dict(material=material,phi_ev=k[1],matched_samples=len(rows),
                        closest_gap_nm=k[2],closest_field_v_nm=k[3],closest_voltage_v=k[4],
                        min_relative_error=err,log_ratio=g,ratio=math.exp(g),
                        log_barrier_term=d1,log_vacuum_term=d2,log_vacuum_fn_term=e1,
                        log_barrier_poisson_term=e2,
                        min_log_ratio=min(r[1] for r in rows),max_log_ratio=max(r[1] for r in rows),
                        **{f'pass_{int(t*100)}pct':sum(r[2]<=t for r in rows) for t in (.01,.05,.10,.20)}))
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=ROOT/'experiments/ev06/planar.csv')
    p.add_argument('--output',type=Path,default=ROOT/'build/mv-audit/planar-screen.csv')
    a=p.parse_args();rows=audit(a.input);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
