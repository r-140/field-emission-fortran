"""Generate voltage-dependent curves without changing the three EV-04 laws."""
from pathlib import Path
import csv
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.special import logsumexp

from ev02 import MESHES
from ev03 import LEVELS, crossings, write_csv
from ev03_reference import PHI, currents
from ev04 import cap_barrier, image_profiles
from ev04_barrier import BarrierDomain
from ev04_potential import cap_profiles
from ev04c_supply import curved_supply

LAWS=('planar_mg','curved_mg','energy_resolved')
# Empirical interpolation check, not an error bound on the physics.
CURVE_TOL=.005
MAX_DEPTH=7


@dataclass
class Curve:
    voltage: np.ndarray
    current_na: np.ndarray
    # Interpolate log I against 1/V, with PCHIP's monotonicity preservation.
    def __post_init__(self):
        if (len(self.voltage)<2 or not np.all(np.isfinite(self.voltage))
                or not np.all(np.isfinite(self.current_na)) or np.any(self.voltage<=0) or np.any(np.diff(self.voltage)<=0)
                or np.any(self.current_na<=0) or np.any(np.diff(self.current_na)<=0)):
            raise ValueError('Non-monotone curve')
        self.p=PchipInterpolator(1/self.voltage[::-1],np.log(self.current_na[::-1]),extrapolate=False)

    def __call__(self,v):
        if not self.voltage[0]<=v<=self.voltage[-1]:
            raise ValueError('Voltage outside resolved curve')
        return float(np.exp(self.p(1/v)))

    def inverse(self,target):
        if not self.current_na[0]<=target<=self.current_na[-1]:
            raise ValueError('Current outside resolved curve')
        if target==self.current_na[0]:
            return float(self.voltage[0])
        if target==self.current_na[-1]:
            return float(self.voltage[-1])
        return brentq(lambda v:float(self.p(1/v))-np.log(target),
                      self.voltage[0],self.voltage[-1],xtol=1e-11)


class Direct:
    """Fixed geometry and image interaction; recompute at each vacuum voltage."""
    def __init__(self,gap,n):
        self.n=n
        self.s,self.x,_,self.profiles=cap_profiles(gap,n)
        self.images=image_profiles(self.s,self.x,n,gap)

    def planar(self,v):
        n=self.n; s=self.s
        return float(currents(v,s.field[:3*n],s.area[:3*n])[1])

    def __call__(self,v):
        n=self.n; s=self.s
        planar=self.planar(v)
        if not np.isfinite(planar) or planar<=0:
            raise BarrierDomain('planar_common_domain_invalid')
        flank=currents(v,s.field[n:3*n],s.area[n:3*n])[1]
        logs=[]
        for j in range(n):
            field=v*s.field[j]
            barrier=cap_barrier('both_anode',field,v,self.profiles[j],self.images[j])
            result=curved_supply(field,PHI,barrier,self.x[j,-1])
            # Same EV-04C cap midpoint integral: J in A/m², area in nm², output nA.
            ring=result.log_mg+np.log(s.area[j])-9*np.log(10.)
            logs.append((ring,ring+np.log(result.ratios[3])))
        # Retain exactly the unchanged conical flank contribution for both curved laws.
        curved=np.exp(logsumexp(logs,axis=0))+flank
        return np.r_[planar,curved]


def previous_points():
    """Only EV-04B/C model predictions, never experimental currents as curve nodes."""
    with Path('experiments/ev04/comparison.csv').open() as f:
        planar={(int(r['gap_nm']),int(r['mesh']),float(r['voltage_v'])):float(r['mg_na'])
                for r in csv.DictReader(f) if r['mode']=='both_anode' and r['status']=='ok'}
    with Path('experiments/ev04c/nanogap.csv').open() as f:
        return {(int(r['gap_nm']),int(r['mesh']),float(r['voltage_v'])):
                np.array([planar[(int(r['gap_nm']),int(r['mesh']),float(r['voltage_v']))],
                          float(r['mg_na']),float(r['nonlinear_kemble_na'])])
                for r in csv.DictReader(f) if r['status']=='ok'}


def make_curves(gap,n,vs,prior,tol=CURVE_TOL):
    d=Direct(gap,n)
    # Choose a low-voltage bracket via planar MG, which is the largest of the
    # three at the checked points. Never silently omit unresolved curved panels.
    lo=brentq(lambda v:d.planar(v)-1.5,vs[0]*.15,vs[0])
    try:
        low=d(lo)
    except BarrierDomain:
        # Trial 2 nA planar voltage if the entire curved barrier cannot be resolved.
        lo=brentq(lambda v:d.planar(v)-2,lo,vs[0]); low=d(lo)
    if np.max(low)>2*(1+1e-10):
        raise ValueError('Lower curve endpoint does not bracket all crossings')
    nodes={lo:low}
    records={lo:'direct'}
    for v in vs:
        key=(gap,n,float(v))
        # Reuse the earlier validated three-model control at exactly the old voltage.
        nodes[v]=prior[key] if key in prior else d(v); records[v]='ev04_control' if key in prior else 'direct'
    # At least one direct re-evaluation per curve checks the imported baseline.
    direct=d(vs[1])
    np.testing.assert_allclose(direct,nodes[vs[1]],rtol=2e-8)
    nodes[vs[1]]=direct; records[vs[1]]='direct_control'
    err=[]; checked={}
    for depth in range(MAX_DEPTH):
        voltage=np.array(sorted(nodes))
        val=np.array([nodes[v] for v in voltage])
        curves=[Curve(voltage,val[:,i]) for i in range(len(LAWS))]
        added=0; iteration=[]
        for a,b in zip(voltage,voltage[1:]):
            # Independent test at the midpoint in reciprocal voltage.
            mid=2/(1/a+1/b)
            actual=checked.get(mid)
            if actual is None:
                actual=d(mid);checked[mid]=actual
            prediction=np.array([c(mid) for c in curves])
            error=float(np.max(abs(prediction/actual-1)))
            iteration.append(error)
            if error>tol:
                nodes[mid]=actual;records[mid]='direct_refinement';added+=1
        err=iteration
        if not added:
            break
    else:
        raise ValueError('Curve interpolation did not converge')
    rows=[dict(gap_nm=gap,mesh=n,voltage_v=v,source=records[v],
               **{f'{law}_na':nodes[v][i] for i,law in enumerate(LAWS)})
          for v in sorted(nodes)]
    checks=[dict(gap_nm=gap,mesh=n,lo_v=a,hi_v=b,mid_v=2/(1/a+1/b),max_relative_error=e)
            for a,b,e in zip(voltage,voltage[1:],err)]
    return rows,checks


def generate(output,meshes=MESHES):
    prior=previous_points(); rows=[];checks=[]
    groups=crossings(Path('experiments/ev01/summary.csv'))
    for gap,vs in groups.items():
        for n in meshes:
            print(f'EV-05 curves: gap {gap} nm, {n} cap panels',flush=True)
            a,b=make_curves(gap,n,vs,prior)
            print(f'  {len(a)} nodes, maximum midpoint error {max(r["max_relative_error"] for r in b):.3%}',flush=True)
            rows.extend(a);checks.extend(b)
            # Checkpoint after each curve, no completed result is lost.
            write_csv(output/'curves.csv',rows);write_csv(output/'curve-checks.csv',checks)
    return rows,checks


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/ev05'))
    parser.add_argument('--mesh',type=int,nargs='+',default=MESHES)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    generate(args.output,args.mesh)
