"""Restrict each interval decision to a predeclared subset of MV-09E stencils."""
import math

from mv09d_design import LAWS_TESTED
from mv09e_policy import REF, ORDER, METRICS, Limits, decide, screen
from mv09e_report import audit_grid, values_for, label
from mv09f_sweep import CASES, LEVELS, PLANS, support


def choose(plan,checks,limits,*,plans=PLANS):
    centers=plans[plan]
    if set(checks)!={(key,j) for key in ORDER for j in centers}:
        raise ValueError('incomplete or unexpected evidence')
    if any(not math.isfinite(test[k]) or test[k]<0 for test in checks.values() for k in METRICS):
        raise ValueError('invalid screen')
    if plan=='mv09e':
        return decide(checks,limits)[1]
    def passes(key):
        return all(checks[key,j][k]<=getattr(limits,k) for k in METRICS for j in centers)
    if not passes(REF):
        return None
    return next(key for key in ORDER if passes(key))


def prepare(name,plan,raw):
    """Only receive rows for requested voltages, including derivative neighbors."""
    centers=PLANS[plan]
    grid=support(centers)
    rows=audit_grid(name,raw,grid)
    values=values_for(rows,CASES[name][1],grid,centers)
    checks={(key,j):screen(values,key,j) for key in ORDER for j in centers}
    # Each level builds one model, shared by both laws and all voltages.
    # A stitched dense study uses the setup time of the original grid.
    setup=sum(float(rows[l,LAWS_TESTED[0],grid[0]]['setup_s']) for l in LEVELS)
    seconds=setup+sum(float(r['pair_s']) for r in rows.values())
    return checks,values,seconds


def qualify(name,plan,raw):
    checks,_,seconds=prepare(name,plan,raw)
    selected=choose(plan,checks,Limits(CASES[name][2]))
    summary=dict(study=name,plan=plan,centers=len(PLANS[plan]),voltages=len(support(PLANS[plan])),
                 references=len(raw)//len(LAWS_TESTED),pairs=len(raw),selected=label(selected),
                 qualification_s=seconds)
    return summary,checks


def recover(cost,reference,replay):
    """First integer number of new sweeps covering the qualification expense."""
    if any(not math.isfinite(t) or t<=0 for t in (cost,reference,replay)):
        raise ValueError('invalid timing')
    if reference<=replay:
        return None
    return math.ceil(cost/(reference-replay))
