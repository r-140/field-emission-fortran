"""Experimental, current-only vacuum solver selection at fixed emission law."""
from dataclasses import dataclass, asdict
import math
import os
from time import perf_counter

import numpy as np
from ev04_barrier import BarrierDomain
from mv08b import ROOT, BASE, LAWS
from mv08b2 import build_fast
from mv08b6 import TransferPair, MATERIALS, design, LIMIT

OUT=ROOT/'build/mv09a'
ARCHIVE=ROOT/'experiments/mv09a'
MODES=('laplace','poisson','auto')
MARGIN=.001  # Absolute 0.1 percentage point reserve, empirical, not a bound.
B6=frozenset((r,d,m,f) for _,r,d,m,f in design())


@dataclass(frozen=True)
class Case:
    radius_nm: float
    gap_nm: float
    metal: str
    field_v_nm: float
    law: str

    def supported(self):
        # Deliberately limited to the B.6 parameter range. The fixed aspect
        # and discretisation come from TransferPair and BASE.
        return (self.law in LAWS and self.metal in MATERIALS
                and 3<=self.radius_nm<=6 and 10<=self.gap_nm<=40
                and 7<=self.field_v_nm<=(12 if self.metal=='Pt' else 9))

    def eligible(self):
        return (self.radius_nm,self.gap_nm,self.metal,self.field_v_nm) in B6 or self in EXTENSION


# Predeclared test cases absent from B.6. Only the listed laws at these
# four additional points are included in the experimental shortcut scope.
EXTENSION=(
    Case(3.,10.,'Mo',8.5,'fn'),
    Case(6.,40.,'W',8.5,'energy_resolved'),
    Case(3.5,30.,'Mo',8.25,'curved_mg'),
    Case(5.5,15.,'Pt',8.15,'planar_mg'),
)


def gate(probe,tolerance):
    """Decide without reading a closed solution. Fail closed on bad probes."""
    if not math.isfinite(tolerance) or tolerance<=0:
        raise ValueError('positive finite relative tolerance required')
    if probe.get('probe_status')!='ok':
        return 'probe_failed',None
    l,p=probe.get('probe_laplace_na'),probe.get('probe_current_na')
    if not all(x is not None and math.isfinite(x) and x>0 for x in (l,p)):
        return 'probe_failed',None
    excess=l/p-1
    if not math.isfinite(excess) or excess<0:
        return 'unexpected_response',None
    limit=min(tolerance,LIMIT)
    if excess>limit:
        return 'over_limit',excess
    if excess+MARGIN>limit:
        return 'margin',excess
    return 'within_limit',excess


def residual_limits(v):
    return {'charge_residual':BASE.tolerance,'current_residual':BASE.tolerance,
            'position_residual_nm':.01*BASE.soft_nm,'flight_residual':BASE.tolerance,
            'energy_error_v':5e-5*v,'boundary_residual_v':1e-8,
            'uncovered_fraction':.005,'flux_balance':1e-8}


class CurrentPair(TransferPair):
    """B.6 probe and B.2 adaptive Poisson closure, independently callable."""

    def vacuum(self,law,v):
        # The BEM is linear at zero beam charge. Scale both normal fields
        # and sampled potential drops by the same applied vacuum voltage.
        groups,flank,_=self.emission(law,v*self.s.field[:3*self.n],lambda:v*self.unit[:,1:])
        total=float(groups.sum()+flank)
        if not math.isfinite(total) or total<=0:
            raise BarrierDomain('invalid_vacuum_current')
        return total

    def closed(self,law,v,empty,high):
        # B.6 continuation conventions. Use the same initialisation for
        # forced Poisson and fallback. Never seed from a known reference.
        iterations=0
        for scale in ((.35,.12) if high else (1.,)):
            ans=self.solve(law,v,delta=0.,resistance=0.,initial_current=scale*empty,
                           iteration_tolerance=BASE.tolerance,max_step=BASE.max_step,
                           initial_mixing=.5 if high else .85)
            iterations+=ans['iterations']
            if ans['status']=='ok':
                break
        if ans['status']!='ok':
            return dict(status='unconverged',detail=ans['status'],iterations=iterations)
        checks=residual_limits(v)
        value=float(ans['poisson_na'])
        if not (math.isfinite(value) and value>0 and
                all(0<=ans[k]<=bound for k,bound in checks.items())):
            return dict(status='unconverged',detail='residual_guard',iterations=iterations)
        return dict(status='ok',current_na=value,iterations=iterations,
                    **{k:float(ans[k]) for k in checks})

    def route(self,case,mode,tolerance,result):
        v=case.field_v_nm/float(self.s.field[0])
        result.update(voltage_v=v,phi_ev=self.phi)
        if mode=='laplace':
            result.update(selected='laplace',reason='forced',current_na=self.vacuum(case.law,v),
                          status='ok')
            return
        empty=None
        if mode=='auto' and case.eligible() and tolerance>MARGIN:
            start=perf_counter()
            try:
                probe=self.first_update(case.law,v)
            except (BarrierDomain,ArithmeticError,np.linalg.LinAlgError) as ex:
                probe=dict(probe_status=str(ex))
            result.update(probe,probe_s=perf_counter()-start)
            reason,excess=gate(probe,tolerance)
            result.update(reason=reason,estimate=excess)
            if reason=='within_limit':
                # The probe current is a diagnostic only. Return Laplace.
                result.update(selected='laplace',status='ok',current_na=float(probe['probe_laplace_na']))
                return
            if excess is not None:
                # first_update leaves the adaptive vacuum launch sites in
                # place. Its charged re-evaluation only touches local_rings.
                empty=float(probe['probe_laplace_na'])
        else:
            result['reason']=('forced' if mode=='poisson' else
                              'unvalidated_case' if not case.eligible() else 'tight_tolerance')
        result['selected']='poisson'
        if empty is None:
            empty=self.vacuum(case.law,v)
        result.update(self.closed(case.law,v,empty,case.field_v_nm>=10))


def solve(case,mode='auto',tolerance=LIMIT):
    """Run one fresh fixed-law calculation. No campaign archives are needed."""
    start=perf_counter()
    if mode not in MODES or not math.isfinite(tolerance) or tolerance<=0:
        raise ValueError('invalid vacuum mode or tolerance')
    result=dict(**asdict(case),mode=mode,tolerance=tolerance,selected='none',
                status='unsupported',reason='outside_scope',detail='',current_na=None,
                estimate=None,setup_s=0.,probe_s=0.,iterations=0)
    if case.supported():
        result['reason']='initialization_failed'
        try:
            model=CurrentPair(case.radius_nm,case.gap_nm,case.metal,BASE)
            result['setup_s']=perf_counter()-start
            model.route(case,mode,tolerance,result)
        except (BarrierDomain,ArithmeticError,np.linalg.LinAlgError) as ex:
            result.update(status='unconverged',detail=str(ex),current_na=None)
    result['elapsed_s']=perf_counter()-start
    return result


def native(out):
    out.mkdir(parents=True,exist_ok=True)
    os.environ['EV06D_NATIVE']=str(build_fast(out))


def main():
    import argparse
    import json
    import sys
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign',choices=('report','run','benchmark'),
                   default='run' if sys.argv[1:] else 'report')
    p.add_argument('--output',type=Path,default=OUT)
    p.add_argument('--mode',choices=MODES,default='auto')
    p.add_argument('--law',choices=LAWS,default='curved_mg')
    p.add_argument('--metal',choices=tuple(MATERIALS),default='W_Li')
    p.add_argument('--radius-nm',type=float,default=4.)
    p.add_argument('--gap-nm',type=float,default=20.)
    p.add_argument('--field-v-nm',type=float,default=8.)
    p.add_argument('--tolerance',type=float,default=LIMIT,help='relative current tolerance, e.g. 0.05')
    a=p.parse_args()
    if a.campaign=='run':
        case=Case(a.radius_nm,a.gap_nm,a.metal,a.field_v_nm,a.law)
        if not all(map(math.isfinite,(a.tolerance,a.radius_nm,a.gap_nm,a.field_v_nm))) or a.tolerance<=0:
            p.error('finite inputs and positive tolerance required')
        native(a.output)
        result=solve(case,a.mode,a.tolerance)
        print(json.dumps(result,indent=2,allow_nan=False))
        if result['status']!='ok':
            raise SystemExit(2)
        return
    from mv09a_report import report
    if a.campaign=='benchmark':
        from mv09a_benchmark import benchmark
        benchmark(a.output)
        report(a.output,a.output)
    else:
        report(ARCHIVE,a.output/'archive-report')


if __name__=='__main__':
    main()
