"""MV-08B.5 radius and aspect-ratio sweep at matched empty first-ring field."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
import os

from ev02_field import field
from ev04_barrier import BarrierDomain
from mv08b import ROOT, BASE, LAWS, revision, atomic_json
from mv08b2 import AdaptivePair, build_fast
from mv08b_report import write

OUT=ROOT/'build/mv08b5'
ARCHIVE=ROOT/'experiments/mv08b5'
RADII=(3.,4.,6.)
ASPECTS=(200.,400.,600.)
TRAIN=tuple((r,a) for r in RADII for a in ASPECTS)
HOLDOUT=tuple((r,a) for r in (3.5,5.) for a in (300.,500.))
GAP=20
NOMINAL=8.


def geometry(r,a):
    # EV-03 mesh convention. The arc angle and flank slope are EV-02 defaults.
    return dict(radius=r,height=r*a,flank_spacing=r/4)


def bias(r,a):
    # Calibrate once on N=32 vacuum. Never re-tune for the charged branch.
    f,_=field(GAP,BASE.mesh,**geometry(r,a))
    return NOMINAL/float(f[0])


def job(r,a,law,v):
    return dict(gap_nm=GAP,nominal_first_ring_v_nm=NOMINAL,voltage_v=v,
                law=law,controls=asdict(BASE),bias_log_offset=0.,method='gauss',
                study='holdout' if (r,a) in HOLDOUT else 'grid',level='base',
                aspect=a,run_id=f'b5-r{r:g}-a{a:g}-{law}')


class GeometryPair(AdaptivePair):
    def __init__(self,r,a,controls=BASE):
        self.shape=geometry(r,a)
        super().__init__(GAP,controls,geometry=self.shape)

    def electrostatics(self,v,r,z,q):
        # Record the incident beam at the accepted field solve. Keep the
        # input charge distinct from the outgoing trajectory quadrature.
        self.beam=(r.copy(),z.copy(),q.copy())
        return super().electrostatics(v,r,z,q)

    def paired_full(self,j):
        row=super().paired_full(j)
        row.update(radius_nm=self.shape['radius'],height_nm=self.shape['height'])
        if row['status']=='ok':
            row.update(max_moment_residual=self.moment_error,
                       normalized_arc_nodes=self.nodes.tolist())
            if j['law']=='energy_resolved':
                for key,val in zip(('beam_r_nm','beam_z_nm','beam_electrons'),self.beam):
                    row[key]=val.tolist()
        return row


def compute(task):
    r,a,law,v=task
    j=job(r,a,law,v)
    try:
        return GeometryPair(r,a).paired_full(j)
    except BarrierDomain as ex:
        c=j.pop('controls')
        return dict(j,**c,radius_nm=r,height_nm=r*a,status='domain_error',
                    reason=str(ex),laplace_status='unknown',poisson_status='unknown')


def simulate(out,workers):
    out.mkdir(parents=True,exist_ok=True)
    os.environ['EV06D_NATIVE']=str(build_fast(out))
    tasks=[(r,a,l,v) for r,a in TRAIN+HOLDOUT for v in [bias(r,a)] for l in LAWS]
    rev=revision(True)
    rows=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for fut in as_completed([pool.submit(compute,t) for t in tasks]):
            row=fut.result()
            row['revision']=rev
            atomic_json(out/(row['run_id']+'.json'),row)
            rows.append(row)
            print(len(rows),row['run_id'],row['status'],row.get('poisson_status'),flush=True)
    write(out/'runs.csv',sorted(rows,key=lambda r:r['run_id']))


def main():
    import argparse
    from pathlib import Path
    from mv08b5_report import report
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('report','all','geometry','checks','crossing'),
                        default='report')
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=2)
    a=parser.parse_args()
    if a.workers<1:
        parser.error('workers must be positive')
    if a.campaign=='report':
        report(ARCHIVE,a.output/'archive-report')
        return
    if a.campaign in ('all','geometry'):
        simulate(a.output,a.workers)
    if a.campaign in ('all','checks'):
        from mv08b5_barrier import barriers
        from mv08b5_transport import transport
        source=a.output if a.campaign=='all' else ARCHIVE
        transport(source,a.output,a.workers)
        barriers(source,a.output,a.workers)
    if a.campaign in ('all','crossing'):
        from mv08b5_crossing import crossings
        crossings(a.output,a.workers)
    if a.campaign=='all':
        report(a.output,a.output)


if __name__=='__main__':
    main()
