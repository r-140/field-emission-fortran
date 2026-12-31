"""MV-09C joint selection. Only total emitted current has an automatic budget."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import math
from time import perf_counter

import numpy as np
from ev04_barrier import BarrierDomain
from mv08b import BASE, LAWS
from mv08b_report import write
from mv08b6 import LIMIT, MATERIALS, design
from mv09a import CurrentPair, MARGIN, MODES, native
from mv09b import Point, CURVED, REFERENCE, RESERVE, select_law
from mv09c_sweep import OUT, ARCHIVE

TOLS=(.05,.10,.15)


def remaining(tolerance,law_cost):
    # I(m,S)/I(ER,P) = [I(m,S)/I(m,P)] [I(m,P)/I(ER,P)].
    # Combine magnitudes, never credit opposing signs as extra headroom.
    return max(0.,(tolerance-law_cost)/(1+law_cost))


def combined(a,b):
    return a+b+a*b


def scope(law,solver):
    if law=='auto':
        return 'total_vs_er_poisson' if solver=='auto' else 'law_at_fixed_solver'
    return 'solver_at_fixed_law' if solver=='auto' else 'forced'


def solve(point,law='auto',solver='auto',tolerance=LIMIT,*,model_factory=None):
    if model_factory is None:
        model_factory=CurrentPair
    start=perf_counter()
    if solver not in MODES or law not in ('auto',*LAWS):
        raise ValueError('unknown law or solver')
    if not math.isfinite(tolerance) or tolerance<=0:
        raise ValueError('positive finite tolerance required')
    result=dict(**asdict(point),requested_law=law,requested_solver=solver,tolerance=tolerance,
                scope=scope(law,solver),status='unsupported',detail='',current_na=None,
                law='none',solver='none',law_reason='outside_scope',solver_reason='outside_scope',
                iterations=0,probe_s=0.,estimate=None,joint_estimate=None)
    if point.case(REFERENCE).supported():
        try:
            model=model_factory(point.radius_nm,point.gap_nm,point.metal,BASE)
            result['setup_s']=perf_counter()-start
            selected,reason,estimate=select_law(model,point,law,tolerance)
            cost=estimate+RESERVE if law=='auto' and selected==CURVED else 0.
            budget=remaining(tolerance,cost)
            result.update(law=selected,law_reason=reason,law_estimate=estimate,
                          law_cost=cost,solver_budget=budget)
            branch=dict(current_na=None,iterations=0,probe_s=0.,estimate=None,detail='')
            try:
                # MV-09A enforces its own 5% cap, eligibility and reserve.
                model.route(point.case(selected),solver,budget,branch)
            except (BarrierDomain,ArithmeticError,np.linalg.LinAlgError) as ex:
                branch.update(status='unconverged',detail=str(ex))
            if branch['status']!='ok' and law=='auto' and selected!=REFERENCE:
                # A failed shortcut cannot be returned as an accepted current.
                # Preserve an explicitly forced vacuum solver on retry.
                result.update(failed_detail=branch['detail'],law_reason='approximation_failed',
                              law=REFERENCE,law_cost=0.,solver_budget=tolerance)
                model=model_factory(point.radius_nm,point.gap_nm,point.metal,BASE)
                branch=dict(current_na=None,iterations=0,probe_s=0.,estimate=None,detail='')
                model.route(point.case(REFERENCE),'poisson' if solver=='auto' else solver,
                            tolerance,branch)
                if solver=='auto':
                    branch['reason']='reference_retry'
            result.update(solver=branch.pop('selected','none'),
                          solver_reason=branch.pop('reason','failed'),**branch)
            if result['status']=='ok' and result['scope']=='total_vs_er_poisson':
                field_cost=result['estimate']+MARGIN if result['solver']=='laplace' else 0.
                total=combined(result['law_cost'],field_cost)
                if total>tolerance+1e-12:
                    raise ArithmeticError('joint budget exceeded')
                result.update(solver_cost=field_cost,joint_estimate=total)
        except (BarrierDomain,ArithmeticError,np.linalg.LinAlgError) as ex:
            result.update(status='unconverged',detail=str(ex),current_na=None)
    result['elapsed_s']=perf_counter()-start
    return result


def group_runs(case):
    block,r,d,m,f=case
    rows=[]
    for tol in TOLS:
        row=solve(Point(r,d,m,f),tolerance=tol)
        rows.append(dict(study=block,**row))
    print(r,d,m,f,[r['status'] for r in rows],flush=True)
    return rows


def campaign(out,workers):
    native(out)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        batches=list(pool.map(group_runs,design()))
    write(out/'automatic.csv',[r for batch in batches for r in batch])


def main():
    import argparse
    import json
    from pathlib import Path
    import sys
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign',choices=('run','report','all','sweep','automatic'),
                   default='run' if sys.argv[1:] else 'report')
    p.add_argument('--output',type=Path,default=OUT)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--law',choices=('auto',*LAWS),default='auto')
    p.add_argument('--solver',choices=MODES,default='auto')
    p.add_argument('--metal',choices=tuple(MATERIALS),default='W_Li')
    p.add_argument('--radius-nm',type=float,default=4.)
    p.add_argument('--gap-nm',type=float,default=20.)
    p.add_argument('--field-v-nm',type=float,default=8.)
    p.add_argument('--tolerance',type=float,default=LIMIT)
    a=p.parse_args()
    if a.workers<1:
        p.error('positive worker count required')
    if a.campaign=='run':
        if not all(map(math.isfinite,(a.tolerance,a.radius_nm,a.gap_nm,a.field_v_nm))) or a.tolerance<=0:
            p.error('finite inputs and positive relative tolerance required')
        native(a.output)
        result=solve(Point(a.radius_nm,a.gap_nm,a.metal,a.field_v_nm),a.law,a.solver,a.tolerance)
        print(json.dumps(result,indent=2,allow_nan=False))
        if result['status']!='ok':
            raise SystemExit(2)
        return
    if a.campaign in ('sweep','all'):
        from mv09c_sweep import sweep,verify_match
        sweep(a.output,a.workers)
        verify_match(a.output)
    if a.campaign in ('automatic','all'):
        campaign(a.output,a.workers)
    if a.campaign in ('report','all'):
        from mv09c_report import report
        if a.campaign=='report':
            report(ARCHIVE,a.output/'archive-report')
        else:
            report(a.output,a.output)


if __name__=='__main__':
    main()
