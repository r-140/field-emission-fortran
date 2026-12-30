"""Direct fixed-voltage 5% current crossings for energy-resolved emission."""
import math
import os
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import brentq

from mv08b2 import AdaptivePair, Controls, build_fast, request
from mv08b import job_id, source_voltages
from mv08b_report import write


def refine(evaluate,lo,hi,tol=.05):
    """Refine a sign-changing current-ratio bracket using only resolved solves."""
    def residual(v):
        value=evaluate(float(v))
        if not math.isfinite(value):
            raise ValueError('unresolved crossing')
        return abs(value)-tol
    if residual(lo)*residual(hi)>0:
        return {'status':'no_bracket'}
    root=brentq(residual,lo,hi,xtol=1.e-5,rtol=1.e-8)
    # Verify a finite signed bracket around the root. This is a sampled
    # crossing of this particular solver, with no numerical error bound.
    left=max(lo,root*.9995)
    right=min(hi,root*1.0005)
    a,b=residual(left),residual(right)
    ok=a*b<=0 and abs(residual(root))<1e-5
    return dict(status='bracket_verified' if ok else 'unresolved_crossing',
                voltage_v=root,error=evaluate(root),lo_v=left,hi_v=right,
                lo_error=evaluate(left),hi_error=evaluate(right),tolerance=tol)


def solve_crossing(args):
    gap,n,g,out=args
    law='energy_resolved'
    # F labels refer to the common N=32 empty vacuum geometry in MV06.
    scale=source_voltages()[gap,8.]/8.
    config=Controls(mesh=n,groups=g,tolerance=5e-5)
    model=AdaptivePair(gap,config)
    cache={}
    def evaluate(v):
        if v not in cache:
            j=request(gap,law,n,g,tolerance=config.tolerance)
            j.update(voltage_v=v,nominal_first_ring_v_nm=v/scale,study='threshold')
            j['run_id']=job_id(j)
            r=model.paired_full(j)
            cache[v]=r
            if r['status']!='ok':
                raise ValueError(r['status'])
        r=cache[v]
        return r['laplace_current_na']/r['poisson_current_na']-1
    try:
        # Fixed bracket chosen from the existing 8 and 13 V/nm screens.
        result=refine(evaluate,scale*7.5,scale*9.5)
    except (ValueError,RuntimeError) as ex:
        result=dict(status='unresolved',reason=str(ex))
    result.update(gap_nm=gap,mesh=n,groups=g,law=law,solves=len(cache),
                  nominal_v_nm=result.get('voltage_v',float('nan'))/scale)
    path=out/f'{gap}-{n}-{g}.csv'
    write(path,[cache[v] for v in sorted(cache)])
    print(result,flush=True)
    return result


def crossings(out,workers,extended=False):
    out.mkdir(parents=True,exist_ok=True)
    os.environ['EV06D_NATIVE']=str(build_fast(out))
    jobs=[(gap,n,g,out) for gap in (5,80)
          for n,g in ([(32,6),(48,6),(32,8)] if extended else [(32,6)])]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=list(pool.map(solve_crossing,jobs))
    write(out/'crossings.csv',rows)
    return rows
