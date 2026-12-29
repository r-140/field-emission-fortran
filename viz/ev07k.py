"""EV-07K: positive two-node meridional quadrature and footprint monitor.

The existing EV-07I moving stationary Poisson iteration is inherited.
Every two-node block uses the discrete current measure, not uniform area.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from dataclasses import asdict,replace
import hashlib
import json
import math
from pathlib import Path
import numpy as np

from ev04_barrier import BarrierDomain
from ev05_curve import LAWS
from ev06d import preceding
from ev07f import forward
from ev07g import Native,build,LAUNCH,representatives
from ev07h import BASE,ident,difference,read_rows,write_rows
from ev07i import Quadrature,WeightedModel,Nodes,partitions,MEAN
from ev07j import point_meta,verify,archived,atomic_json,tail_rows

ROOT=Path(__file__).resolve().parents[1]
METHODS=('moment','moment_leverage')
# Numerical monitor weights: 20% uniform floor, 40% flux,
# 40% vacuum impact variance contribution. Not material parameters.
LEVERAGE_MONITOR=(.20,.40,.40)

def two_nodes(s,q):
    """Two-point Gauss rule for a positive discrete measure.

    Return ordered nodes in the support and physical integrated currents.
    The symmetric 2x2 Jacobi matrix integrates moments through degree 3.
    Normalize coordinates to the local block for numerical conditioning.
    """
    s=np.asarray(s,float);q=np.asarray(q,float)
    if s.ndim!=1 or q.shape!=s.shape or not len(s) or not np.isfinite(s).all() or not np.isfinite(q).all() or np.any(q<0):
        raise ValueError('invalid current measure')
    total=float(q.sum());lo=float(s.min());hi=float(s.max())
    if total<=0:return np.full(2,(lo+hi)/2),np.zeros(2)
    if hi==lo:return np.full(2,lo),np.full(2,total/2)
    t=(s-lo)/(hi-lo);w=q/total
    mu=float(w@t);variance=float(w@(t-mu)**2)
    # A degenerate measure is a single point; split its weight equally
    # between coincident nodes so labels remain fixed for the solver.
    if variance<=1e-28:return np.full(2,lo+(hi-lo)*mu),np.full(2,total/2)
    a1=float(w@(t*(t-mu)**2)/variance)
    eigen,v=np.linalg.eigh([[mu,np.sqrt(variance)],[np.sqrt(variance),a1]])
    if eigen[0]<-1e-10 or eigen[-1]>1+1e-10:raise ValueError('node outside support')
    return lo+(hi-lo)*np.clip(eigen,0,1),total*v[0]**2

def leverage_partitions(guide,impact,blocks):
    """Equidistribute a frozen positive monitor of cap flux and optical leverage."""
    q=np.asarray(guide,float);xy=np.asarray(impact,float)
    n,k=q.shape
    if xy.shape!=(n,k,2) or not np.isfinite(xy).all() or np.any(q<0) or not 1<=blocks<=n or q.sum()<=0:
        raise ValueError('invalid vacuum guide')
    center=np.sum(q[...,None]*xy,axis=(0,1))/q.sum()
    # Contribution of each panel to trace(C), about the full vacuum centroid.
    f=q.sum(axis=1);lev=(q*np.sum((xy-center)**2,axis=2)).sum(axis=1)
    uniform=np.full(n,1/n)
    norm=lambda x:x/x.sum() if x.sum()>0 else uniform
    a,b,c=LEVERAGE_MONITOR
    monitor=a*uniform+b*norm(f)+c*norm(lev)
    cum=np.r_[0.,np.cumsum(monitor)];edges=[0]
    for j in range(1,blocks):
        low=edges[-1]+1;high=n-(blocks-j)
        edges.append(low+int(np.argmin(abs(cum[low:high+1]-j/blocks))))
    return np.array(edges+[n])

class MomentQuadrature(Quadrature):
    def __init__(self,m,phi,guide,groups,angular,case,impact=None):
        if groups%2:raise ValueError('two-node rule requires even trajectory budget')
        blocks=groups//2
        super().__init__(m,phi,guide,groups,angular,'adaptive',case)
        self.edges=(partitions(guide[:self.n],m.s.area[:self.n],blocks,True) if impact is None
                    else leverage_partitions(guide[:self.n]@self.shares,impact,blocks))
        self.moment_errors=np.zeros(4)
    def rule(self,current):
        c=np.asarray(current[:self.n],float)
        if c.shape!=(self.n,self.k) or not np.isfinite(c).all() or np.any(c<0):raise ValueError('invalid cap current')
        weights=[];ss=[];aa=[]
        error=np.zeros(4)
        scale=self.arc[-1]
        for a,b in zip(self.edges[:-1],self.edges[1:]):
            # Apply the same conservative angular assignment as EV-07I.
            # Each column is the integrated current J*dS vs meridional arc.
            block=c[a:b];q=block@self.shares
            f=q.sum(axis=0);am=block.sum(axis=0)@(self.shares*self.delta)
            angle=self.centers+np.divide(am,f,out=np.zeros_like(f),where=f>0)
            s=np.empty((2,self.angular));w=np.empty_like(s)
            for k in range(self.angular):
                s[:,k],w[:,k]=two_nodes(self.sc[a:b],q[:,k])
                for p in range(4):
                    target=q[:,k]@(self.sc[a:b]/scale)**p
                    actual=w[:,k]@(s[:,k]/scale)**p
                    error[p]=max(error[p],abs(actual-target)/max(f[k],1e-300))
            ss.extend(s.ravel());weights.extend(w.ravel());aa.extend(np.tile(angle,2))
        self.moment_errors=error
        if np.max(error)>1e-10:raise BarrierDomain('meridional_moment_residual')
        return np.asarray(ss),np.asarray(aa),np.asarray(weights)
    def flux(self,current):return self.rule(current)[2]
    def nodes(self,current):
        s,angle,flux=self.rule(current)
        # Interpolate onto the same piecewise-linear cap and smooth
        # normalized normal used by EV-07I; work function is Fourier
        # interpolated in azimuth and linearly in meridian.
        r=np.interp(s,self.arc,self.rn);z=np.interp(s,self.arc,self.zn)
        surface=np.column_stack((r*np.cos(angle),r*np.sin(angle),z))
        nr=np.interp(s,self.sc,self.m.s.nr[:self.n]);nz=np.interp(s,self.sc,self.m.s.nz[:self.n])
        nn=np.hypot(nr,nz);nr/=nn;nz/=nn
        normals=np.column_stack((nr*np.cos(angle),nr*np.sin(angle),nz))
        coeff=np.array([np.interp(s,self.sc,self.phi[:,k].real)+1j*np.interp(s,self.sc,self.phi[:,k].imag)
                        for k in self.modes]).T
        basis=np.exp(1j*angle[:,None]*self.modes);basis[:,1:]*=2
        if self.k%2==0:basis[:,-1]*=.5
        origin=MEAN-(coeff*basis).sum(axis=1).real
        starts=surface+LAUNCH*normals
        keep,index,restore=representatives(self.groups,self.angular,self.case)
        if (not np.allclose(starts,restore(starts[keep]),rtol=1e-9,atol=1e-9)
            or not np.allclose(normals,restore(normals[keep]),rtol=1e-9,atol=1e-9)
            or not np.allclose(origin,origin[keep][index],rtol=1e-9,atol=1e-9)
            or not np.allclose(flux,flux[keep][index],rtol=1e-9,atol=1e-9*max(flux.max(),1.))):
            raise BarrierDomain('launch_symmetry_mismatch')
        if not math.isclose(flux.sum(),np.sum(current[:self.n]),rel_tol=1e-12,abs_tol=1e-12):
            raise BarrierDomain('launch_flux_not_conserved')
        return Nodes(starts,normals,origin,flux,s,angle,surface)

class MomentModel(WeightedModel):
    def __init__(self,gap,c,native,method):
        super().__init__(gap,c,native,'adaptive')
        if method not in METHODS:raise ValueError(method)
        self.method=method
    def prepare(self,case,law,terminal,max_step):
        self.configure(case)
        v,cur,_=forward(self.m,law,terminal,self.phi,self.pfield,self.pprofile)
        initial=self.make_field(v);impact=None
        if self.method=='moment_leverage':
            # Vacuum-only guide with one meridional representative per
            # original panel, at the same A angular grouping. Freeze its
            # variance-based partition before space-charge iteration.
            guide=Quadrature(self.m,self.phi,cur,self.n,self.angular,'weighted',case)
            g=self.groups;self.groups=self.n
            try:
                self.apply_nodes(guide.nodes(cur))
                guess=np.full(self.n*self.angular,self.empty_flight.max()/np.sqrt(v))
                paths=self.trace(initial,guess,max_step)
                impact=paths.impact.reshape(self.n,self.angular,2)
            finally:self.groups=g
        self.quad=MomentQuadrature(self.m,self.phi,cur,self.groups,self.angular,case,impact)
        old=self.quad.nodes(cur);self.apply_nodes(old)
        guess=np.full(self.groups*self.angular,self.empty_flight.max()/np.sqrt(v))
        empty=self.trace(initial,guess,max_step)
        self._vacuum_cache[law,terminal,max_step]=(v,cur,empty)
        return v,cur,empty,old

def config(g):return replace(BASE,groups=g)
def key(model,c,method):return ident(model,c)+'|'+method
def run(job):
    model,c,method,path=job;gap,case,law=model
    terminal=float(preceding()[gap,64,10,law]['terminal_v'])
    meta=point_meta(model,c);meta.update(quadrature=method,run_key=key(model,c,method))
    row=dict(meta,method='moving',terminal_v=terminal,source_scale=1,physical_normal=False,status='not_run',provenance='EV-07K:recomputed')
    pp=[];hh=[]
    try:
        m=MomentModel(gap,c,Native(path),method);m.case=case
        r,p,n,matched,h=m.moving(law,terminal,c,verbose=True);row.update(r)
        row.update({f'moment_residual_{i}':float(e) for i,e in enumerate(m.quad.moment_errors)})
        row['blocks']=c.groups//2
        for i in range(len(n.flux)):
            pp.append(dict(meta,group=i//c.angular_groups,sector=i%c.angular_groups,
                           s_nm=n.s[i],angle_rad=n.angle[i],surface_x_nm=n.surface[i,0],surface_y_nm=n.surface[i,1],
                           surface_z_nm=n.surface[i,2],flux_na=n.flux[i],x_nm=p.impact[i,0],y_nm=p.impact[i,1],
                           matched_x_nm=matched.impact[i,0],matched_y_nm=matched.impact[i,1],flight_fs=p.flight[i]))
        for it,I,qe,ie,pos,te,lp in h:
            hh.append(dict(meta,iteration=it,current_na=I,charge_residual=qe,current_residual=ie,
                           position_residual_nm=pos,flight_residual=te,launch_residual_nm=lp))
        if not verify(row,pp,hh):row['status']='invalid_stationary_record'
    except (BarrierDomain,ValueError,RuntimeError,ArithmeticError,np.linalg.LinAlgError) as e:
        row['status']='solver_error:'+str(e)
    print('EV-07K',row['run_key'],row['status'],row.get('poisson_na'),flush=True)
    return dict(row=row,points=pp,history=hh)

def plan(campaign):
    if campaign=='pilot':
        p=(5,'pair','energy_resolved');l=(80,'single','energy_resolved')
        return [(p,config(g),m) for g in (4,6,8) for m in METHODS]+[(l,config(6),'moment')]
    return [( (gap,case,law),config(g),m) for gap in (5,80) for case in ('pair','single')
            for law in LAWS for g in (4,6,8,12) for m in METHODS]

def signature():
    h=hashlib.sha256()
    paths=sorted((ROOT/'viz').rglob('*.py'))+sorted((ROOT/'viz/native').glob('*.c'))
    paths+=[ROOT/'experiments/ev06/nanogap.csv']
    paths+=sorted((ROOT/'experiments/ev07i').rglob('*.csv'))
    paths+=sorted((ROOT/'experiments/ev07j').rglob('*.csv'))
    for p in paths:
        h.update(str(p.relative_to(ROOT)).encode());h.update(p.read_bytes())
    return h.hexdigest()

def analyze(records):
    rows=[r['row'] for r in records.values() if verify(r['row'],r['points'],r['history'])]
    edges=[]
    for gap,case,law in sorted({(int(r['gap_nm']),r['case'],r['law']) for r in rows}):
        rr=[r for r in rows if (int(r['gap_nm']),r['case'],r['law'])==(gap,case,law)]
        for m in ('adaptive',*METHODS):
            group=sorted([r for r in rr if r['quadrature']==m],key=lambda r:int(r['groups']))
            for a,b in zip(group,group[1:]):
                edges.append(dict(gap_nm=gap,case=case,law=law,quadrature=m,from_groups=a['groups'],to_groups=b['groups'],**difference(a,b)))
    return edges

def export(out,records,expected):
    ordered=[records[k] for k in sorted(records)]
    for name,rows in [('raw.csv',[r['row'] for r in ordered]),('impacts.csv',[p for r in ordered for p in r['points']]),
                      ('history.csv',[p for r in ordered for p in r['history']]),
                      ('tail.csv',[p for r in ordered for p in tail_rows(r)]),('transitions.csv',analyze(records))]:
        write_rows(out/name,rows)
    atomic_json(out/'summary.json',dict(expected_new=len(expected),attempted_new=sum(k in records for k in expected),
       valid_new=sum(k in records and verify(records[k]['row'],records[k]['points'],records[k]['history']) for k in expected),
       archive=sum(r['row']['quadrature']=='adaptive' for r in ordered)))

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--campaign',choices=('pilot','full'),default='pilot')
    p.add_argument('--workers',type=int,default=3);p.add_argument('--output',type=Path,default=Path('build/ev07k-pilot'))
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True);cp=out/'records';cp.mkdir(exist_ok=True)
    expected={key(m,c,q):(m,c,q) for m,c,q in plan(a.campaign)}
    # Retain exact-budget EV-07I adaptive records and available 12-node
    # finer controls, using the EV-07J archive validator.
    old={ident(m,c):(m,c) for m,c,_ in plan(a.campaign)}
    old.update({ident(m,config(12)):(m,config(12)) for m,_,_ in plan(a.campaign)})
    # EV-07J archived() covers only EV-07I pilot/refinement. The optional
    # full campaign therefore has sparse old controls, never fabricated.
    records=archived(old)
    manifest=dict(signature=signature(),campaign=a.campaign)
    mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:p.error('checkpoint inputs differ')
    atomic_json(mp,manifest)
    def dest(k):return cp/(hashlib.sha256(k.encode()).hexdigest()+'.json')
    for f in cp.glob('*.json'):
        r=json.loads(f.read_text());k=r['row']['run_key']
        if k not in expected or f!=dest(k):raise ValueError('unexpected checkpoint')
        records[k]=r
    native=build(out/'poisson-fourier.so');export(out,records,expected)
    pending=sorted((v for k,v in expected.items() if k not in records),key=lambda j:(j[0][0],j[1].groups),reverse=True)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for fut in as_completed([pool.submit(run,(*v,str(native))) for v in pending]):
            r=fut.result();k=r['row']['run_key'];atomic_json(dest(k),r);records[k]=r;export(out,records,expected)
    print((out/'summary.json').read_text())
if __name__=='__main__':main()
