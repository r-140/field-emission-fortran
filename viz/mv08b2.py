"""MV-08B.2 axisymmetric flux quadrature, optical checks and high-field repeats."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import json
import os
from pathlib import Path
import subprocess
import time
from types import SimpleNamespace

import numpy as np

from ev04_barrier import BarrierDomain
from ev06d_transport import retrace
from mv08b import (ROOT, BASE, Controls, CurvedPair, LAWS, campaign, make_job,
                   atomic_json, revision)
from mv08b_report import write

OUT=ROOT/'build/mv08b2'


def build_fast(out):
    so=(out/'mv08b2-ring.so').resolve()
    so.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run([os.environ.get('CC','cc'),'-std=c99','-O3','-march=native',
                    '-fopenmp-simd','-fno-math-errno','-ffp-contract=off','-shared','-fPIC',
                    str(ROOT/'viz/native/mv08b2_ring.c'),'-lm','-o',str(so)],check=True)
    return so


def gauss_flux(x,q,count):
    """Gauss rule for the current-weighted discrete measure on the cap."""
    x,q=np.asarray(x,float),np.asarray(q,float)
    if (x.ndim!=1 or x.shape!=q.shape or not np.isfinite(x).all() or
        not np.isfinite(q).all() or np.any(q<0) or not np.all(np.diff(x)>0)
        or not 1<=count<=np.count_nonzero(q)):
        raise ValueError('invalid meridional current support')
    # The initial vector represents integrated panel currents J_j A_j.
    # A fully reorthogonalized Krylov basis projects multiplication by arc
    # onto polynomials of degree < count. No signed flux is introduced.
    total=q.sum()
    basis=[np.sqrt(q/total)]
    for _ in range(1,count):
        v=x*basis[-1]
        for _ in range(2):
            for u in basis:
                v-=u*(u@v)
        norm=np.linalg.norm(v)
        if norm<1e-14:
            raise BarrierDomain('degenerate_flux_rule')
        basis.append(v/norm)
    u=np.array(basis)
    nodes,vec=np.linalg.eigh((u*x)@u.T)
    weights=total*vec[0]**2
    if nodes[0]<x[0]-1e-12 or nodes[-1]>x[-1]+1e-12:
        raise BarrierDomain('node_outside_cap')
    # Check all moments through degree 2G-1 on the normalized cap arc.
    residual=max(abs(weights@(nodes**p)-q@(x**p))/total for p in range(2*count))
    if residual>1e-10:
        raise BarrierDomain('flux_moment_mismatch')
    return nodes,weights,residual


class AdaptivePair(CurvedPair):
    """Update all G meridional nodes with the actual current in each iteration."""
    def emission(self,law,f,profile_drop):
        cap,cone=self.local_rings(law,f,profile_drop)
        x=(np.arange(self.n)+.5)/self.n
        t,weights,res=gauss_flux(x,cap,self.groups)
        self.moment_error=max(getattr(self,'moment_error',0.),res)
        # Linear interpolation on the very same polygonal BEM meridian.
        # Interpolate then normalize normals before applying the launch offset.
        vertices=np.arange(self.n+1)/self.n
        surface=np.column_stack([np.interp(t,vertices,v[:self.n+1]) for v in (self.rn,self.zn)])
        normals=np.column_stack([np.interp(t,x,v[:self.n]) for v in (self.s.nr,self.s.nz)])
        self.normals=normals/np.linalg.norm(normals,axis=1)[:,None]
        self.starts=surface+self.launch*self.normals
        self.nodes=t
        return weights,float(cone.sum()),f

    def solve(self,law,applied,**kwargs):
        # Seed the moving source on the adaptive vacuum rays. The original
        # pilot's uniformly grouped trajectories have different node labels.
        old=self.paths
        _,_,field,_=self.electrostatics(applied,old.r,old.z,np.zeros(len(old.r)))
        p=retrace(field,self.starts,self.normals,old.flight_fs_at_1v/np.sqrt(applied),
                  self.segments,outside=self.outside,rtol=self.rtol,max_step=kwargs['max_step'])
        scale=np.sqrt(applied)
        self.paths=SimpleNamespace(r=p.r,z=p.z,dt=p.dt*scale,flight_fs_at_1v=p.flight*scale)
        try:
            return super().solve(law,applied,**kwargs)
        finally:
            self.paths=old


def request(gap,law,mesh,groups,mode='gauss',nominal=8.,**changes):
    c=replace(BASE,mesh=mesh,groups=groups,**changes)
    j=make_job(gap,nominal,law,c)
    j['method']=mode
    return j


def jobs_for(name):
    if name=='high':
        return [dict(j,method='legacy') for j in campaign('high') if j['study']=='high_combined']
    if name=='optics':
        return [request(d,l,n,g) for d in (5,80) for l in LAWS
                for n,g in ((32,4),(32,6),(32,8),(24,6),(48,6))]
    if name=='all-rings':
        return [request(d,'energy_resolved',32,32,mode='legacy') for d in (5,80)]
    if name=='controls':
        return [request(d,l,32,6,**{key:value}) for d in (5,80)
                for l in ('curved_mg','energy_resolved')
                for key,value in [('launch_nm',.12),('soft_nm',.08),('launch_nm',.20),('soft_nm',.16)]]
    raise ValueError(name)


def compute(j):
    start=time.monotonic()
    cls=AdaptivePair if j['method']=='gauss' else CurvedPair
    try:
        model=cls(j['gap_nm'],Controls(**j['controls']))
        row=model.paired_full(j)
        if j['method']=='gauss' and row['status']=='ok':
            row.update(max_moment_residual=model.moment_error,
                       normalized_arc_nodes=model.nodes.tolist())
    except (ValueError,RuntimeError,ArithmeticError) as ex:
        row={k:v for k,v in j.items() if k!='controls'}
        row.update(**j['controls'],status='solver_error',error=str(ex))
    row['elapsed_s']=time.monotonic()-start
    return row


def run(jobs,out,workers):
    out.mkdir(parents=True,exist_ok=True)
    os.environ['EV06D_NATIVE']=str(build_fast(out))
    by={};pending=[]
    rev=revision(True)
    for j in jobs:
        path=out/(j['run_id']+'-'+j['method']+'.json')
        if path.exists():
            row=json.loads(path.read_text())
            if row['status']=='ok' and row.get('revision')==rev and row['run_id']==j['run_id'] and row['method']==j['method']:
                by[j['run_id']]=row
                continue
        pending.append((j,path))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(compute,j):(j,p) for j,p in pending}
        for fut in as_completed(futures):
            j,path=futures[fut]
            row=fut.result()
            row['revision']=rev
            atomic_json(path,row)
            by[j['run_id']]=row
            print(len(by),len(jobs),j['gap_nm'],j['law'],row['status'],row.get('error',''),
                  row.get('poisson_status',''),round(row['elapsed_s'],1),flush=True)
    rows=[by[j['run_id']] for j in jobs]
    write(out/'runs.csv',rows)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('report','optics','all-rings','controls',
                        'high','threshold','threshold-extended','all'),default='report')
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=2)
    a=parser.parse_args()
    if a.workers<1:
        parser.error('workers must be positive')
    from mv08b2_report import report
    if a.campaign=='report':
        report(ROOT/'experiments/mv08b2',a.output/'archive-report')
        return
    names=['optics','controls','all-rings','high','threshold-extended'] if a.campaign=='all' else [a.campaign]
    for name in names:
        if name.startswith('threshold'):
            from mv08b2_crossings import crossings
            crossings(a.output/name,a.workers,name=='threshold-extended')
        else:
            run(jobs_for(name),a.output/name,a.workers)
    report(a.output,a.output)


if __name__=='__main__':
    main()
