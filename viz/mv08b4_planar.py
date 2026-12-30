"""Planar current thresholds, logarithmic slopes and Fortran cross-check."""
from functools import lru_cache
import math
import os
from pathlib import Path
import subprocess

from scipy.optimize import brentq

from ev06_planar import solve_planar
from mv06_planar import MATERIALS
from mv08b import ROOT
from mv08b_report import write

PLANAR=('fn','planar_mg','energy_resolved')
GAPS=(5,80,500)
FIELDS=(4.,7.5)
H=(.01,.005)
LIMIT=.05


def build_reference(out):
    out=Path(out).resolve()
    out.mkdir(parents=True,exist_ok=True)
    exe=out/'mv08b4_reference'
    sources=[ROOT/'src'/f'{s}.f90' for s in ('emission','murphy_good','energy_supply','space_charge')]
    subprocess.run([os.environ.get('FC','gfortran'),'-std=f2008','-O3','-J',str(out),
                    *sources,ROOT/'example/mv08b4_reference.f90','-o',exe],check=True)
    return exe


def reference(exe,lines):
    result=subprocess.run([exe],input=''.join(lines),capture_output=True,text=True)
    if result.returncode:
        raise RuntimeError(result.stderr)
    data=[tuple(map(float,s.split())) for s in result.stdout.splitlines()]
    if len(data)!=len(lines) or not all(math.isfinite(x) for r in data for x in r):
        raise ValueError('incomplete Fortran reference')
    return data


@lru_cache(maxsize=4096)
def point(law,phi,gap,f):
    # F [V/nm] times d [nm] gives the fixed vacuum bias in volts.
    a=solve_planar(f*gap,gap,phi,law)
    return a['theta'],a['log_laplace'],a['log_poisson']


def discrepancy(values):
    # Ratio relative to the self-consistent Poisson current density.
    return math.expm1(values[1]-values[2])


def crossings(law,phi,gap):
    def residual(f):
        return discrepancy(point(law,phi,gap,f))-LIMIT
    # Keep every observed sign change. Absence of one is local to this scan.
    grid=[3.+i*.25 for i in range(21)]
    values=[residual(x) for x in grid]
    roots=[x for x,v in zip(grid,values) if v==0.]
    for i,(l,r) in enumerate(zip(grid,grid[1:])):
        if values[i]*values[i+1]<0:
            roots.append(brentq(residual,l,r,xtol=1.e-10))
    return sorted(roots)


def slope(trial,f,h,i):
    # Central difference d ln J / d ln V at fixed gap, re-closing each bias.
    return (trial[f*math.exp(h)][i]-trial[f*math.exp(-h)][i])/(2*h)


def planar(out,exe):
    rows,derivatives,thresholds=[],[],[]
    for name,phi in MATERIALS.items():
        for d in GAPS:
            for law in PLANAR:
                meta=dict(metal=name,phi_ev=phi,gap_nm=d,law=law)
                roots=crossings(law,phi,d)
                fields={3.,8.,*FIELDS}
                for f in FIELDS:
                    fields.update(f*math.exp(sign*h) for h in H for sign in (-1,1))
                for f in roots:
                    fields.update([f,f*.9995,f*1.0005])
                fields=sorted(fields)
                py={f:point(law,phi,d,f) for f in fields}
                inputs=[f'{PLANAR.index(law)+1} {phi} {d*f:.17g} {d} 0\n' for f in fields]
                ft=dict(zip(fields,reference(exe,inputs)))
                for f in fields:
                    a,b=py[f],ft[f]
                    if len(b)!=3 or not 0<b[0]<=1:
                        raise ValueError('invalid transport ratio')
                    rows.append(dict(**meta,field_v_nm=f,voltage_v=d*f,
                        theta=a[0],log_l=a[1],log_p=a[2],ft_theta=b[0],ft_log_l=b[1],ft_log_p=b[2],
                        delta_theta=b[0]-a[0],rel_l=math.expm1(b[1]-a[1]),rel_p=math.expm1(b[2]-a[2])))
                for f in FIELDS:
                    for idx,solver in enumerate(('laplace','poisson'),start=1):
                        a,b=[slope(py,f,h,idx) for h in H]
                        c,e=[slope(ft,f,h,idx) for h in H]
                        derivatives.append(dict(**meta,solver=solver,field_v_nm=f,
                            slope_h=a,slope_half=b,ft_h=c,ft_half=e,step_change=b/a-1,
                            ft_step_change=e/c-1,ft_vs_python=e/b-1))
                if not roots:
                    thresholds.append(dict(**meta,status='no_sampled_crossing',
                        error_at_3=discrepancy(py[3.]),error_at_8=discrepancy(py[8.])))
                for f in roots:
                    lo,hi=f*.9995,f*1.0005
                    vals=[discrepancy(src[x]) for src in (py,ft) for x in (lo,f,hi)]
                    ok=all((a-LIMIT)*(c-LIMIT)<0 and abs(b-LIMIT)<1e-6
                           for a,b,c in (vals[:3],vals[3:]))
                    thresholds.append(dict(**meta,status='verified' if ok else 'unresolved',
                        field_v_nm=f,voltage_v=d*f,lo_v=d*lo,hi_v=d*hi,
                        error_lo=vals[0],error_root=vals[1],error_hi=vals[2],
                        ft_lo=vals[3],ft_root=vals[4],ft_hi=vals[5]))
                print(name,d,law,roots,flush=True)
    write(out/'planar.csv',rows)
    write(out/'slopes.csv',derivatives)
    write(out/'thresholds.csv',thresholds)
