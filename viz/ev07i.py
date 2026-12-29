"""EV-07I: current-weighted and adaptive launch quadrature for EV-07G.

The surface emission integral and Fourier-Poisson kernel are unchanged.
Only the represented beam source quadrature is varied. Adaptive partitions
are built from the vacuum current and frozen during the stationary solve;
positions and group weights are updated with the actual current each step.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass, replace
import hashlib
import json
import math
from pathlib import Path
import numpy as np

from ev04_barrier import BarrierDomain
from ev05 import R_SHANK
from ev05_curve import LAWS
from ev06d import preceding
from ev07 import contact
from ev07d import MEAN
from ev07f import forward, emission, azimuth
from ev07g import Model, Native, build, LAUNCH, NA_FS_TO_ELECTRONS, representatives
from ev07h import BASE, Controls, footprint, difference, check_row, read_rows, write_rows

ROOT=Path(__file__).resolve().parents[1]
METHODS=('weighted','adaptive')
MIDPOINT='midpoint'
# Numerical adaptive monitor weights (not material parameters). A positive
# uniform floor represents weakly emitting cap regions, while integrated
# current and local J variation place more nodes in active regions.
MONITOR=(.15,.60,.25)

def partitions(guide,area,groups,adaptive):
    """Integer, contiguous nonempty meridional blocks, covering all panels."""
    guide=np.asarray(guide,float);area=np.asarray(area,float)
    n=len(guide)
    if guide.ndim!=2 or len(area)!=n or not 1<=groups<=n or np.any(guide<0) or np.any(area<=0):
        raise ValueError('invalid cap guide')
    if not adaptive:
        return np.r_[0,np.flatnonzero(np.diff(np.arange(n)*groups//n))+1,n]
    # Current is already integrated over each sector's area. Divide by the
    # area per sector for current density; differences of J give a monitor,
    # weighted again by panel area so tiny panels are not overrepresented.
    f=guide.sum(axis=1)
    j=guide*guide.shape[1]/area[:,None]
    grad=np.zeros_like(j)
    d=np.abs(np.diff(j,axis=0))
    if n>1:
        grad[:-1]+=.5*d;grad[1:]+=.5*d
    grad+=.5*(np.abs(j-np.roll(j,1,axis=1))+np.abs(j-np.roll(j,-1,axis=1)))
    g=grad.sum(axis=1)*area/guide.shape[1]
    uniform=np.full(n,1/n)
    norm=lambda x: x/x.sum() if x.sum()>0 else uniform
    monitor=MONITOR[0]*uniform+MONITOR[1]*norm(f)+MONITOR[2]*norm(g)
    c=np.r_[0.,np.cumsum(monitor)];edges=[0]
    for b in range(1,groups):
        lo=edges[-1]+1;hi=n-(groups-b)
        k=lo+int(np.argmin(abs(c[lo:hi+1]-b/groups)))
        edges.append(k)
    return np.array(edges+[n])

def angular_shares(k,angular):
    a=azimuth(k);cent=azimuth(angular)
    delta=np.angle(np.exp(1j*(a[:,None]-cent)))
    nearest=np.isclose(abs(delta),abs(delta).min(axis=1,keepdims=True),rtol=0,atol=1e-12)
    return nearest/nearest.sum(axis=1,keepdims=True),delta

@dataclass
class Nodes:
    starts:np.ndarray
    normals:np.ndarray
    origin:np.ndarray
    flux:np.ndarray
    s:np.ndarray
    angle:np.ndarray
    surface:np.ndarray

class Quadrature:
    def __init__(self,m,phi,guide,groups,angular,method,case):
        self.m=m;self.n=m.n;self.k=m.k;self.groups=groups;self.angular=angular
        self.method=method;self.case=case
        self.edges=partitions(guide[:self.n],m.s.area[:self.n],groups,method=='adaptive')
        self.shares,self.delta=angular_shares(self.k,angular)
        self.rn=m.rn[:self.n+1];self.zn=m.zn[:self.n+1]
        self.arc=np.r_[0.,np.cumsum(np.hypot(np.diff(self.rn),np.diff(self.zn)))]
        self.sc=(self.arc[:-1]+self.arc[1:])/2
        # Boundary work function is sampled on the original BEM collocation
        # centers; Fourier interpolation in angle, linear in meridian.
        self.phi=np.fft.rfft(phi[:self.n],axis=1)/self.k
        self.modes=np.arange(self.phi.shape[1])
        self.centers=azimuth(angular)
        self.ga=np.tile(self.centers,groups)
    def flux(self,current):
        c=np.asarray(current[:self.n],float)
        return np.concatenate([c[a:b].sum(axis=0)@self.shares for a,b in zip(self.edges[:-1],self.edges[1:])])
    def nodes(self,current):
        c=np.asarray(current[:self.n],float)
        if c.shape!=(self.n,self.k) or not np.isfinite(c).all() or np.any(c<0):
            raise ValueError('invalid cap current')
        weights=[];ss=[];aa=[]
        for a,b in zip(self.edges[:-1],self.edges[1:]):
            # Each physical surface cell has integrated current J*dS.
            # Angular ties are split conservatively, and s and angular
            # displacement are averaged with exactly those same weights.
            block=c[a:b];i=block.sum(axis=0)@self.shares
            sm=(self.sc[a:b,None]*block).sum(axis=0)@self.shares
            am=block.sum(axis=0)@(self.shares*self.delta)
            pick=(self.sc[a]+self.sc[b-1])/2
            ss.extend(np.divide(sm,i,out=np.full_like(i,pick),where=i>0))
            aa.extend(self.centers+np.divide(am,i,out=np.zeros_like(i),where=i>0))
            weights.extend(i)
        s=np.asarray(ss);angle=np.asarray(aa);flux=np.asarray(weights)
        # Exact mirror/rotation symmetry is required by the inherited
        # compressed Fourier source/ODE solver. Canonical and restored
        # points agree to roundoff on these symmetric maps.
        r=np.interp(s,self.arc,self.rn);z=np.interp(s,self.arc,self.zn)
        surface=np.column_stack((r*np.cos(angle),r*np.sin(angle),z))
        # Smooth cap normal interpolated between collocation normals, then
        # normalized. Position itself lies on the piecewise-linear BEM cap.
        nr=np.interp(s,self.sc,self.m.s.nr[:self.n])
        nz=np.interp(s,self.sc,self.m.s.nz[:self.n])
        nn=np.hypot(nr,nz);nr/=nn;nz/=nn
        normals=np.column_stack((nr*np.cos(angle),nr*np.sin(angle),nz))
        coeff=np.array([np.interp(s,self.sc,self.phi[:,k].real)+1j*np.interp(s,self.sc,self.phi[:,k].imag)
                        for k in self.modes]).T
        basis=np.exp(1j*angle[:,None]*self.modes)
        basis[:,1:]*=2
        if self.k%2==0:basis[:,-1]*=.5
        ph=(coeff*basis).sum(axis=1).real
        origin=MEAN-ph
        starts=surface+LAUNCH*normals
        keep,index,restore=representatives(self.groups,self.angular,self.case)
        if (not np.allclose(starts,restore(starts[keep]),rtol=1e-9,atol=1e-9)
            or not np.allclose(normals,restore(normals[keep]),rtol=1e-9,atol=1e-9)
            or not np.allclose(origin,origin[keep][index],rtol=1e-9,atol=1e-9)
            or not np.allclose(flux,flux[keep][index],rtol=1e-9,atol=1e-9*max(flux.max(),1.))):
            raise BarrierDomain('launch_symmetry_mismatch')
        if not math.isclose(flux.sum(),c.sum(),rel_tol=1e-12,abs_tol=1e-12):
            raise BarrierDomain('launch_flux_not_conserved')
        return Nodes(starts,normals,origin,flux,s,angle,surface)

def moment(flux,angle,order):
    return float(abs(np.asarray(flux)@np.exp(1j*order*np.asarray(angle)))/np.sum(flux))

class WeightedModel(Model):
    def __init__(self,gap,c,native,method):
        super().__init__(gap,c.mesh,c.azimuth,c.modes,c.groups,c.angular_groups,
                         c.segments,c.soft_nm,native)
        if method not in METHODS:raise ValueError(method)
        self.method=method
    def apply_nodes(self,n):
        self.starts=n.starts;self.normals=n.normals;self.origin=n.origin
    def prepare(self,case,law,terminal,max_step):
        self.configure(case)
        v,cur,_=forward(self.m,law,terminal,self.phi,self.pfield,self.pprofile)
        self.quad=Quadrature(self.m,self.phi,cur,self.groups,self.angular,self.method,case)
        old=self.quad.nodes(cur);self.apply_nodes(old)
        initial=self.make_field(v)
        empty=self.trace(initial,self.empty_flight/np.sqrt(v),max_step)
        self._vacuum_cache[law,terminal,max_step]=(v,cur,empty)
        return v,cur,empty,old
    def group_flux(self,current):
        return self.quad.flux(current)
    def moving(self,law,terminal,c,verbose=False):
        v0,cur0,empty,old=self.prepare(self.case,law,terminal,c.max_step)
        initial=self.make_field(v0)
        # Independently solve the inherited fixed-path charge problem on the
        # vacuum representatives; this is only an initial guess.
        fixed,p,_,flux,_,_,_=self.solve(law,terminal,fixed=True,tol=c.tolerance,max_step=c.max_step)
        total=fixed['poisson_na'];xyz=p.xyz.copy();flight=p.flight.copy()
        q=flux[:,None]*p.dt*NA_FS_TO_ELECTRONS
        previous=old.starts.copy()
        history=[]
        mixing=.85
        for it in range(1,31):
            v=terminal-contact(MEAN,'coupled')-R_SHANK*total*1e-9
            if v<=0:raise BarrierDomain('nonpositive_vacuum_voltage')
            field,f,profile,boundary,induced,beam=self.state(v,xyz.reshape(-1,3),q.ravel(),law)
            cur=emission(self.m,law,v,self.phi,f,profile)
            emitted=float(cur.sum())
            if not np.isfinite(emitted) or emitted<=0:raise BarrierDomain('invalid_emission_current')
            uncovered=float(cur[self.n:].sum()/emitted)
            if uncovered>.005:raise BarrierDomain('uncovered_transport_flux')
            node=self.quad.nodes(cur);self.apply_nodes(node)
            p=self.trace(field,flight,c.max_step)
            # q = I * Gauss residence-time weight / e; nA/fs converted to SI
            # by the inherited NA_FS_TO_ELECTRONS factor.
            wanted=node.flux[:,None]*p.dt*NA_FS_TO_ELECTRONS
            qe=float(np.sum(abs(wanted-q))/max(wanted.sum(),1e-30))
            ie=abs(emitted-total)/emitted
            pos=float(np.linalg.norm(p.xyz-xyz,axis=-1).max())
            te=float(np.max(abs(p.flight/flight-1)))
            lp=float(np.linalg.norm(node.starts-previous,axis=-1).max())
            bound=.01*c.soft_nm*c.tolerance/2e-4
            history.append((it,emitted,qe,ie,pos,te,lp))
            if verbose:print('iteration',self.gap,self.case,self.method,self.groups,it,
                             f'I={emitted:.6g}',f'charge={qe:.3g}',f'pos={pos:.3g}',f'launch={lp:.3g}',flush=True)
            if max(qe,ie,te)<c.tolerance and max(pos,lp)<bound:
                # Match the final launch nodes in the zero-charge reference:
                # this isolates actual trajectory deflection from the shift
                # in quadrature locations and forward-emission weights.
                matched=self.trace(initial,p.flight*np.sqrt(v/v0),c.max_step)
                w=node.flux/node.flux.sum()
                final=dict(status='ok',iterations=it,poisson_na=emitted,vacuum_na=float(cur0.sum()),
                    vacuum_v=v,charge_electrons=float(wanted.sum()),charge_residual=qe,current_residual=ie,
                    position_residual_nm=pos,flight_residual=te,launch_residual_nm=lp,
                    flux_balance=abs(wanted.sum()-float(node.flux@p.flight)*NA_FS_TO_ELECTRONS)/wanted.sum(),
                    boundary_residual_v=boundary,energy_error_v=p.energy_error,uncovered_fraction=uncovered,
                    anode_residual_v=float(np.max(abs(field.drop(np.array([[0.,0.,self.gap],[1.,2.,self.gap],[5.,7.,self.gap]]))-v))),
                    circuit_residual_v=abs(v+contact(MEAN,'coupled')+emitted*R_SHANK*1e-9-terminal),
                    impact_rms_shift_nm=float(np.sqrt(w@np.sum((p.impact-matched.impact)**2,axis=1))),
                    flux_m1=moment(node.flux,node.angle,1),flux_m2=moment(node.flux,node.angle,2),
                    launch_max_shift_nm=float(np.linalg.norm(node.starts-old.starts,axis=1).max()),
                    launch_s_centroid_nm=float(w@node.s),launch_s_rms_nm=float(np.sqrt(w@(node.s-w@node.s)**2)),
                    partitions=';'.join(map(str,self.quad.edges)))
                final.update(footprint(p.impact,node.flux))
                vac=footprint(empty.impact,old.flux)
                final.update(vacuum_centroid_x_nm=vac['centroid_x_nm'],vacuum_centroid_y_nm=vac['centroid_y_nm'],
                             vacuum_spot_rms_nm=vac['spot_rms_nm'],vacuum_axis_ratio=vac['footprint_axis_ratio'])
                for order in (1,2):
                    exact=moment(cur[:self.n].sum(axis=0),azimuth(self.k),order)
                    final[f'exact_flux_m{order}']=exact
                    final[f'flux_m{order}_error']=abs(exact-final[f'flux_m{order}'])
                return final,p,node,matched,history
            previous=node.starts.copy()
            xyz=(1-mixing)*xyz+mixing*p.xyz
            q=(1-mixing)*q+mixing*wanted
            flight=(1-mixing)*flight+mixing*p.flight
            total=(1-mixing)*total+mixing*emitted
        raise BarrierDomain('adaptive_self_consistency_not_converged')

def run(job):
    gap,case,law,method,groups,mesh,angular,path=job
    c=replace(BASE,mesh=mesh,groups=groups,angular_groups=angular)
    terminal=float(preceding()[gap,64,10,law]['terminal_v'])
    row=dict(gap_nm=gap,case=case,law=law,quadrature=method,method='moving',**asdict(c),
             terminal_v=terminal,source_scale=1,physical_normal=False,status='not_run',
             provenance='EV-07I:recomputed')
    points=[];hist=[]
    try:
        model=WeightedModel(gap,c,Native(path),method);model.case=case
        result,p,n,matched,h=model.moving(law,terminal,c,verbose=True)
        row.update(result)
        for i in range(len(n.flux)):
            points.append(dict(gap_nm=gap,case=case,law=law,quadrature=method,groups=groups,mesh=mesh,
                angular_groups=angular,group=i//angular,sector=i%angular,s_nm=n.s[i],angle_rad=n.angle[i],
                surface_x_nm=n.surface[i,0],surface_y_nm=n.surface[i,1],surface_z_nm=n.surface[i,2],
                flux_na=n.flux[i],x_nm=p.impact[i,0],y_nm=p.impact[i,1],
                matched_x_nm=matched.impact[i,0],matched_y_nm=matched.impact[i,1],flight_fs=p.flight[i]))
        for it,I,qe,ie,pos,te,lp in h:
            hist.append(dict(gap_nm=gap,case=case,law=law,quadrature=method,groups=groups,mesh=mesh,
                             angular_groups=angular,iteration=it,current_na=I,charge_residual=qe,
                             current_residual=ie,position_residual_nm=pos,flight_residual=te,launch_residual_nm=lp))
    except (BarrierDomain,ValueError,RuntimeError,ArithmeticError,np.linalg.LinAlgError) as e:
        row['status']='solver_error:'+str(e)
    print('EV-07I',gap,case,law,method,groups,mesh,angular,row['status'],row.get('poisson_na'),flush=True)
    return row,points,hist

def key(r):
    return (int(r['gap_nm']),r['case'],r['law'],r['quadrature'],int(r['groups']),int(r['mesh']),int(r['angular_groups']))

def plan(campaign):
    # The pilot focuses on the observed group-count failures. More expensive
    # cross-law and mesh/angular repairs are separately runnable.
    samples=[(5,'pair','energy_resolved',g,32,12) for g in (2,4,6,8)]
    samples += [(80,'single','energy_resolved',g,32,12) for g in (4,6)]
    if campaign=='full':
        samples=[(gap,case,law,g,32,12) for gap in (5,80)
                 for case in ('single','pair') for law in LAWS for g in (2,4,6,8,12)]
        samples += [(gap,case,law,6,m,a) for gap in (5,80) for case in ('single','pair')
                    for law in LAWS for m,a in ((48,12),(32,24),(24,12),(32,8))]
    return {(gap,case,law,method,g,m,a) for gap,case,law,g,m,a in samples for method in METHODS}

def archive():
    # EV-07H has already verified the physical controls and reconstructed
    # all covariance tensors from matching EV-07G point maps.
    out={}
    for r in read_rows(ROOT/'experiments/ev07h/raw.csv'):
        if (int(r['mesh']),int(r['azimuth']),int(r['modes']),int(r['angular_groups']),
            int(r['segments']),float(r['soft_nm']),float(r['launch_nm']),float(r['max_step']),float(r['tolerance'])) != (
                32,24,6,12,12,.12,.16,.16,2e-4):continue
        r.update(quadrature=MIDPOINT,provenance='EV-07H:archive')
        if check_row(r):out[key(r)]=r
    return out

def valid(r):
    return check_row(r) and (r['quadrature']==MIDPOINT or
        0<=float(r['launch_residual_nm'])<.01*float(r['soft_nm'])*float(r['tolerance'])/2e-4)

def compare(rows):
    # Compare only equal physical parameters. Adjacent group transitions
    # use the EV-07H tolerance definitions; no synthetic reference numbers.
    series={}
    for r in rows.values():
        k=key(r)
        if k[5:]!=(32,12):continue
        series.setdefault(k[:4],[]).append(r)
    edges=[]
    for k,rr in sorted(series.items()):
        rr.sort(key=lambda r:int(r['groups']))
        for a,b in zip(rr,rr[1:]):
            ga,gb=int(a['groups']),int(b['groups'])
            row=dict(gap_nm=k[0],case=k[1],law=k[2],quadrature=k[3],from_groups=ga,to_groups=gb,
                     status='invalid')
            if valid(a) and valid(b):
                row.update(difference(a,b),status='ok')
            edges.append(row)
    return edges

def signature():
    h=hashlib.sha256()
    for p in (sorted((ROOT/'viz').rglob('*.py'))+sorted((ROOT/'viz/native').glob('*.c'))+
              [ROOT/'experiments/ev06/nanogap.csv',ROOT/'experiments/ev07h/raw.csv']):
        h.update(str(p.relative_to(ROOT)).encode());h.update(p.read_bytes())
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--campaign',choices=('pilot','full'),default='pilot')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--output',type=Path,default=Path('build/ev07i'))
    p.add_argument('--retry-failed',action='store_true')
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    expected=plan(a.campaign);manifest=dict(signature=signature(),campaign=a.campaign)
    mp=out/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:p.error('checkpoint inputs differ; choose fresh output')
    mp.write_text(json.dumps(manifest,indent=2)+'\n')
    rows=archive();points={};hist={}
    if (out/'raw.csv').exists():
        for r in read_rows(out/'raw.csv'):
            if r['quadrature']!=MIDPOINT:
                if key(r) not in expected:raise ValueError('unexpected checkpoint row')
                rows[key(r)]=r
    for name,d in [('impacts.csv',points),('history.csv',hist)]:
        if (out/name).exists():
            for r in read_rows(out/name):d.setdefault(key(r),[]).append(r)
    if a.retry_failed:
        for k,r in list(rows.items()):
            if k in expected and not valid(r):
                rows.pop(k);points.pop(k,None);hist.pop(k,None)
    native=build(out/'poisson-fourier.so')
    def export():
        write_rows(out/'raw.csv',sorted(rows.values(),key=key))
        write_rows(out/'impacts.csv',[r for k in sorted(points) for r in points[k]])
        write_rows(out/'history.csv',[r for k in sorted(hist) for r in hist[k]])
        edges=compare(rows);write_rows(out/'transitions.csv',edges)
        complete=sum(k in rows and valid(rows[k]) for k in expected)
        report=dict(expected_new=len(expected),attempted=sum(k in rows for k in expected),
                    valid_new=complete,archived_midpoint=sum(k[3]==MIDPOINT for k in rows),
                    status='complete' if complete==len(expected) else 'incomplete_or_invalid',
                    acceptance_is_separate=True)
        tmp=out/'summary.json.tmp';tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(out/'summary.json')
    def record(data):
        r,pp,hh=data;k=key(r);rows[k]=r;points[k]=pp;hist[k]=hh;export()
    jobs=[(*k,str(native)) for k in sorted(expected) if k not in rows]
    print('EV-07I',a.campaign,len(jobs),'new stationary configurations',flush=True)
    export()
    if a.workers==1:
        for j in jobs:record(run(j))
    elif jobs:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for f in as_completed([pool.submit(run,j) for j in jobs]):record(f.result())
    print((out/'summary.json').read_text())
if __name__=='__main__':main()
