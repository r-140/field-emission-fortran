"""MV-08B.6. Test transfer of a Laplace current screen across tip conditions."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from functools import lru_cache
from itertools import product
import math
import os

import numpy as np
from ev02_field import field
from ev04_barrier import BarrierDomain
from ev06_tip import NA_FS_TO_ELECTRONS, ring_kernel
from ev06d_transport import retrace
from mv06_planar import MATERIALS
from mv08b import ROOT, BASE, LAWS, atomic_json, read
from mv08b2 import AdaptivePair, build_fast
from mv08b5 import geometry
from mv08b_report import write

ARCHIVE=ROOT/'experiments/mv08b6'
OUT=ROOT/'build/mv08b6'
ASPECT=400.
LIMIT=.05
CONTROLS={'base':BASE,'fine':replace(BASE,mesh=48,groups=8,tolerance=5e-5),
          'soft06':replace(BASE,soft_nm=.06),'soft16':replace(BASE,soft_nm=.16)}


def design():
    """Each ordered tuple is (set, R in nm, gap in nm, metal, F in V/nm)."""
    yield 'anchor',4.,20.,'W_Li',8.
    for case in product((3.,6.),(10.,40.),('W_Li','Pt'),(7.,9.)):
        yield ('factorial',*case)
    # Interior shapes and new work functions. Balance each level of F and
    # alternate its assignment so no single factor determines the field.
    for i,j,k in product(range(2),repeat=3):
        yield 'interior',(3.5,5.5)[i],(15.,30.)[j],('W','Mo')[k],8.+.5*((i+j+k)%2)
    for r,d in product((3.5,5.5),(10.,40.)):
        yield 'stress',r,d,'Pt',12.


@lru_cache(maxsize=128)
def voltage(r,d,f):
    return f/float(field(d,BASE.mesh,**geometry(r,ASPECT))[0][0])


def job(case,law,level='base'):
    study,r,d,metal,f=case
    c=CONTROLS[level]
    return dict(study=study,level=level,radius_nm=r,aspect=ASPECT,height_nm=r*ASPECT,
                gap_nm=d,metal=metal,phi_ev=MATERIALS[metal],nominal_first_ring_v_nm=f,
                voltage_v=voltage(r,d,f),law=law,method='gauss',bias_log_offset=0.,
                controls=asdict(c),run_id=f'b6-r{r:g}-d{d:g}-{metal}-f{f:g}-{law}-{level}')


class TransferPair(AdaptivePair):
    def __init__(self,r,d,metal,controls):
        # Uniform work function (eV) on both cap and flank. W, Mo and Pt
        # follow Michaelson (1977), Table III, doi:10.1063/1.323539.
        # W_Li is the separate 4.50 eV reference assumption from EV-03.
        self.phi=MATERIALS[metal]
        self.controls=controls
        super().__init__(d,controls,geometry=geometry(r,ASPECT))

    def local_rings(self,law,f,profile_drop):
        return super().local_rings(law,f,profile_drop,phi=self.phi)

    def first_update(self,law,v):
        """Use only the vacuum flux and vacuum rays. No closed solution or seed."""
        p=self.paths
        _,coeff,vacuum,_=self.electrostatics(v,p.r,p.z,np.zeros_like(p.r))
        flux,flank,_=self.emission(law,coeff[:3*self.n],lambda:v*self.unit[:,1:])
        total=flux.sum()+flank
        rays=retrace(vacuum,self.starts,self.normals,p.flight_fs_at_1v/np.sqrt(v),
                     self.segments,outside=self.outside,rtol=self.rtol,
                     max_step=self.controls.max_step)
        if rays.energy_error>5e-5*v or flank/total>.005:
            raise BarrierDomain('invalid_vacuum_source')
        # Residence quadrature along the unperturbed rays. Each cap group
        # contributes I_g dt/e electrons at a Gauss-Legendre time node.
        q=flux[self.group]*rays.dt*NA_FS_TO_ELECTRONS
        sigma,coeff,_,boundary=self.electrostatics(v,rays.r,rays.z,q)
        def profile():
            # Add the induced electrode response and subtract the beam
            # potential along each surface normal for the curved laws.
            response=self.influence@sigma-ring_kernel(self.pr,self.pz,rays.r,rays.z,self.gap,self.soft)@q
            return v*self.unit[:,1:]+response.reshape(self.n,-1)
        cap,cone=self.local_rings(law,coeff[:3*self.n],profile)
        # local_rings integrates J times the annular area 2πr ds in nA.
        # The untraced flank enters total current under the same B.5 cutoff.
        updated=cap.sum()+cone.sum()
        if not (math.isfinite(updated) and updated>0 and boundary<1e-8 and q.sum()>0):
            raise BarrierDomain('invalid_one_step')
        return dict(probe_status='ok',probe_laplace_na=total,probe_current_na=updated,
                    probe_charge_electrons=q.sum(),probe_boundary_v=boundary,
                    probe_first_ring_v_nm=coeff[0])

    def run(self,j):
        self.moment_error=0.
        try:
            probe=self.first_update(j['law'],j['voltage_v'])
        except BarrierDomain as ex:
            probe=dict(probe_status=str(ex))
        # The inherited solver starts with a fresh empty-gap emission and
        # retrace. The probe does not supply currents, charge or initial guesses.
        row=super().paired_full(j)
        for k in ('radius_nm','height_nm','phi_ev'):
            row[k]=j[k]
        row.update(probe,max_moment_residual=self.moment_error)
        return row


def compute(task):
    case,laws,level=task
    _,r,d,metal,_=case
    result=[]
    model=None
    for law in laws:
        j=job(case,law,level)
        try:
            if model is None:
                model=TransferPair(r,d,metal,CONTROLS[level])
            row=model.run(j)
        except BarrierDomain as ex:
            c=j.pop('controls')
            row=dict(j,**c,status='domain_error',reason=str(ex),laplace_status='unknown',
                     poisson_status='unknown',probe_status='unknown')
        result.append(row)
        print(j['run_id'],row['status'],row.get('poisson_status'),row['probe_status'],flush=True)
    return result


def refine_cases(rows):
    # For each law take the nearest resolved point on each occupied side.
    # This diagnostic sample is separate from the transfer score.
    jobs={job(c,l)['run_id']:c for c in design() for l in LAWS}
    for law in LAWS:
        candidates=[]
        for r in rows:
            if r['law']==law and r['study']!='anchor' and r['status']=='ok':
                err=abs(float(r['laplace_current_na'])/float(r['poisson_current_na'])-1)
                candidates.append((err-LIMIT,r['run_id']))
        for within in (True,False):
            points=[(abs(e),name) for e,name in candidates if (e<=0)==within]
            if points:
                for level in ('fine','soft06','soft16'):
                    yield jobs[min(points)[1]],(law,),level


def simulate(out,workers,fine=False,source=None):
    out.mkdir(parents=True,exist_ok=True)
    os.environ['EV06D_NATIVE']=str(build_fast(out))
    tasks=list(refine_cases(read(source/'runs.csv'))) if fine else [(c,LAWS,'base') for c in design()]
    rows=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for batch in pool.map(compute,tasks):
            for row in batch:
                atomic_json(out/(row['run_id']+'.json'),row)
                rows.append(row)
    write(out/('refinements.csv' if fine else 'runs.csv'),rows)


def main():
    import argparse
    from pathlib import Path
    from mv08b6_report import report
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('report','base','fine','all'),default='report')
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=2)
    a=parser.parse_args()
    if a.workers<1:
        parser.error('workers must be positive')
    if a.campaign=='report':
        report(ARCHIVE,a.output/'archive-report')
    if a.campaign in ('base','all'):
        simulate(a.output,a.workers)
    if a.campaign in ('fine','all'):
        simulate(a.output,a.workers,True,a.output if a.campaign=='all' else ARCHIVE)
    if a.campaign=='all':
        report(a.output,a.output)


if __name__=='__main__':
    main()
