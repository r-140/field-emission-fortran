"""Experimental choice of emission law for total current at fixed vacuum solver."""
from dataclasses import dataclass, asdict
import math
from time import perf_counter

import numpy as np
from ev04_barrier import BarrierDomain
from mv08b import ROOT, BASE, LAWS
from mv08b6 import LIMIT, MATERIALS
from mv09a import B6, Case, CurrentPair, native
from mv09b_probe import probe

OUT=ROOT/'build/mv09b'
ARCHIVE=ROOT/'experiments/mv09b'
SOLVERS=('laplace','poisson')
REFERENCE='energy_resolved'
CURVED='curved_mg'
CAP=.15
RESERVE=.002  # Empirical 0.2 percentage point reserve, not an error bound.


@dataclass(frozen=True)
class Point:
    radius_nm: float
    gap_nm: float
    metal: str
    field_v_nm: float

    def case(self,law):
        return Case(**asdict(self),law=law)

    def eligible(self):
        return (self.radius_nm,self.gap_nm,self.metal,self.field_v_nm) in B6 or self in NEW


# Additional fixed validation inputs absent from the B.6 comparison.
NEW=(Point(4.5,25.,'Pt',8.3),Point(5.25,25.,'Mo',8.3),Point(5.,18.,'W_Li',7.1))


def choose(estimate,tolerance):
    if not math.isfinite(tolerance) or tolerance<=0:
        raise ValueError('positive finite tolerance required')
    if tolerance<=LIMIT:
        return REFERENCE,'strict_tolerance'
    if estimate is None or not math.isfinite(estimate) or estimate<0:
        return REFERENCE,'invalid_probe'
    ceiling=min(tolerance,CAP)
    if estimate>ceiling:
        return REFERENCE,'over_limit'
    if estimate+RESERVE>ceiling:
        return REFERENCE,'margin'
    return CURVED,'within_limit'


def select_law(model,point,requested,tolerance):
    if requested!='auto':
        return requested,'forced',None
    if not point.eligible():
        return REFERENCE,'unvalidated_case',None
    # In the B.6 comparison no cheaper law passed at 5%. Skip even the
    # one-ring evaluation when the requested budget is that small.
    if tolerance<=LIMIT:
        return REFERENCE,'strict_tolerance',None
    f=point.field_v_nm
    try:
        estimate=probe(point.radius_nm,f,model.phi,f/float(model.s.field[0]),
                       model.profiles[0],model.images[0],model.x[0,-1])
    except (BarrierDomain,ArithmeticError,ValueError):
        return REFERENCE,'probe_failed',None
    law,reason=choose(estimate,tolerance)
    return law,reason,estimate if reason!='invalid_probe' else None


def evaluate(model,point,law,solver):
    # Reuse the MV-09A forced branch only. Each law closes its own charge
    # and trajectories. The vacuum selector never participates in MV-09B.
    result=dict(iterations=0,detail='',current_na=None)
    try:
        model.route(point.case(law),solver,LIMIT,result)
    except (BarrierDomain,ArithmeticError,np.linalg.LinAlgError) as ex:
        result.update(status='unconverged',detail=str(ex),current_na=None)
    result.pop('reason',None)
    result.pop('selected',None)
    return result


def solve(point,solver='poisson',law='auto',tolerance=LIMIT):
    start=perf_counter()
    if solver not in SOLVERS or law not in ('auto',*LAWS):
        raise ValueError('specify a fixed solver and supported emission law')
    if not math.isfinite(tolerance) or tolerance<=0:
        raise ValueError('positive finite tolerance required')
    out=dict(**asdict(point),solver=solver,requested=law,tolerance=tolerance,
             selected='none',status='unsupported',reason='outside_scope',
             current_na=None,detail='',estimate=None,setup_s=0.,selection_s=0.)
    if point.case(REFERENCE).supported():
        try:
            model=CurrentPair(point.radius_nm,point.gap_nm,point.metal,BASE)
            ready=perf_counter()
            selected,reason,estimate=select_law(model,point,law,tolerance)
            out.update(setup_s=ready-start,selection_s=perf_counter()-ready,
                       selected=selected,reason=reason,estimate=estimate)
            ans=evaluate(model,point,selected,solver)
            if law=='auto' and selected!=REFERENCE and ans['status']!='ok':
                # Never promote a failed approximation. Restart the reference
                # on a fresh object to avoid inheriting partial beam state.
                out.update(selected=REFERENCE,reason='approximation_failed',
                           failed_detail=ans['detail'])
                model=CurrentPair(point.radius_nm,point.gap_nm,point.metal,BASE)
                ans=evaluate(model,point,REFERENCE,solver)
            out.update(ans)
        except (BarrierDomain,ArithmeticError,np.linalg.LinAlgError) as ex:
            out.update(status='unconverged',reason='setup_failed',detail=str(ex))
    out['elapsed_s']=perf_counter()-start
    return out


def main():
    import argparse
    import json
    from pathlib import Path
    import sys
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign',choices=('run','report','benchmark'),
                   default='run' if sys.argv[1:] else 'report')
    p.add_argument('--output',type=Path,default=OUT)
    p.add_argument('--solver',choices=SOLVERS,default='poisson')
    p.add_argument('--law',choices=('auto',*LAWS),default='auto')
    p.add_argument('--metal',choices=tuple(MATERIALS),default='W_Li')
    p.add_argument('--radius-nm',type=float,default=4.)
    p.add_argument('--gap-nm',type=float,default=20.)
    p.add_argument('--field-v-nm',type=float,default=8.)
    p.add_argument('--tolerance',type=float,default=LIMIT)
    a=p.parse_args()
    if a.campaign=='run':
        if not all(map(math.isfinite,(a.tolerance,a.radius_nm,a.gap_nm,a.field_v_nm))) or a.tolerance<=0:
            p.error('finite inputs and positive relative tolerance required')
        native(a.output)
        result=solve(Point(a.radius_nm,a.gap_nm,a.metal,a.field_v_nm),a.solver,a.law,a.tolerance)
        print(json.dumps(result,indent=2,allow_nan=False))
        if result['status']!='ok':
            raise SystemExit(2)
        return
    from mv09b_report import report
    if a.campaign=='benchmark':
        from mv09b_benchmark import benchmark
        benchmark(a.output)
        report(a.output,a.output)
    else:
        report(ARCHIVE,a.output/'archive-report')


if __name__=='__main__':
    main()
