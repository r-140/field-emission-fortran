"""Offline, discrete interval qualification using matched forced branches."""
from dataclasses import dataclass
import math

from mv09b import CURVED, REFERENCE
from mv09c import combined
from mv09d_design import G_LIMIT, RMS_LIMIT
from mv09e_sweep import CENTERS, PILOT

REF=(REFERENCE,'poisson')
# Prefer the empty gap, then the cheaper law at the same solver.
ORDER=((CURVED,'laplace'),(REFERENCE,'laplace'),(CURVED,'poisson'),REF)
METRICS=('i','g','rms')


@dataclass(frozen=True)
class Limits:
    i: float
    g: float=G_LIMIT
    rms: float=RMS_LIMIT

    def __post_init__(self):
        if not all(math.isfinite(x) and x>0 for x in vars(self).values()):
            raise ValueError('positive finite budgets required')


def screen(values,branch,j):
    """Charge both isolated errors, then reserve observed numerical shifts."""
    law,solver=branch
    result={}
    for k in METRICS:
        costs=[]
        for level in ('standard','fine'):
            ref=values[level,REF,j][k]
            charged=values[level,(law,'poisson'),j][k]
            candidate=values[level,branch,j][k]
            # Do not reward cancellation of law and vacuum errors.
            costs.append(combined(abs(charged/ref-1),abs(candidate/charged-1)))
        drift=max(abs(values['fine',key,j][k]/values['standard',key,j][k]-1)
                  for key in (branch,REF))
        step=max(values[level,key,j]['step_change']
                 for key in (branch,REF) for level in ('standard','fine')) if k=='g' else 0.
        result[k]=max(costs)+drift+step
        result[k+'_reserve']=drift+step
    return result


def decide(checks,limits):
    """Propose on three centers. A failed verification rejects the full sweep."""
    if set(checks)!={(key,j) for key in ORDER for j in CENTERS}:
        raise ValueError('incomplete qualification table')
    for test in checks.values():
        if any(not math.isfinite(test[k]) or test[k]<0 for k in METRICS):
            raise ValueError('invalid score')
    def misses(key,grid):
        return [k for k in METRICS if any(checks[key,j][k]>getattr(limits,k) for j in grid)]
    # For the reference the approximation cost is zero, but its numerical
    # sensitivity must still fit the budget before a result can be qualified.
    if misses(REF,CENTERS):
        return None,None,'unresolved_reference'
    proposal=next(key for key in ORDER if not misses(key,PILOT))
    if proposal==REF:
        return proposal,REF,'no_pilot_shortcut'
    failed=misses(proposal,[j for j in CENTERS if j not in PILOT])
    if failed:
        return proposal,REF,'verification_failed_'+'_'.join(failed)
    return proposal,proposal,'qualified'
