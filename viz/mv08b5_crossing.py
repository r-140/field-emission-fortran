"""Direct ER radius crossings along H/R=400 at matched nominal field."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace,asdict
import os
from scipy.optimize import brentq
from mv08b2 import build_fast
from mv08b5 import GeometryPair, BASE, bias, job
from mv08b_report import write

LEVELS=((32,6),(32,8),(48,6),(48,8))


def solve(level):
    n,g=level
    controls=replace(BASE,mesh=n,groups=g,tolerance=5e-5)
    cache={}
    def residual(r):
        r=float(r)
        if r not in cache:
            # At any given R use one common N=32 vacuum calibration across
            # all meshes and spin up a new self-consistent moving beam.
            j=job(r,400.,'energy_resolved',bias(r,400.))
            j.update(controls=asdict(controls),study='crossing')
            row=GeometryPair(r,400.,controls).paired_full(j)
            if row['status']!='ok':
                raise RuntimeError(f'unresolved radius {r}: {row["status"]}')
            data={k:row[k] for k in ('radius_nm','aspect','height_nm','gap_nm','law',
                  'voltage_v','mesh','groups','tolerance','laplace_first_ring_v_nm',
                  'laplace_current_na','poisson_current_na','poisson_first_ring_v_nm',
                  'charge_residual','position_residual_nm','status')}
            data['error']=data['laplace_current_na']/data['poisson_current_na']-1
            cache[r]=data
        return cache[r]['error']-.05
    root=brentq(residual,4.,6.,xtol=1.e-5)
    lo,hi=root-.01,root+.01
    if not residual(lo)<0<residual(hi) or abs(residual(root))>1.e-6:
        raise ValueError('unverified radius crossing')
    result=dict(mesh=n,groups=g,radius_nm=root,voltage_v=cache[root]['voltage_v'],
                lo_nm=lo,hi_nm=hi,lo_error=cache[lo]['error'],hi_error=cache[hi]['error'],
                error=cache[root]['error'],solves=len(cache),status='bracket_verified')
    print(result,flush=True)
    return result,[cache[r] for r in sorted(cache)]


def crossings(out,workers):
    out.mkdir(parents=True,exist_ok=True)
    os.environ['EV06D_NATIVE']=str(build_fast(out))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results=list(pool.map(solve,LEVELS))
    write(out/'crossings.csv',[r for r,_ in results])
    write(out/'trials.csv',[trial for _,rows in results for trial in rows])
