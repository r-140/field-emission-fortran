"""Use the B.2 adaptive solver with a uniform, explicit work function."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import os

from mv06_planar import MATERIALS
from dataclasses import asdict
from functools import lru_cache
from ev02_field import field
from mv08b import BASE, LAWS, atomic_json, make_job, revision, job_id
from mv08b2 import AdaptivePair, build_fast
from mv08b_report import write

# W, Mo and Pt use Michaelson (1977), Table III, doi:10.1063/1.323539,
# as in src/materials.f90. Treat each as isotropic and uniform. The original
# Li-type W at 4.50 eV remains an independent archived reference.
METALS=('W','Mo','Pt')


class UniformTip(AdaptivePair):
    def __init__(self,gap,phi):
        self.phi=phi
        super().__init__(gap,BASE)

    def local_rings(self,law,f,profile_drop):
        # Apply the same work function to the cap and flank each iteration.
        return super().local_rings(law,f,profile_drop,phi=self.phi)


@lru_cache(maxsize=1)
def intermediate_voltage():
    # Calibrate the new 20 nm gap once on the same empty N=32 geometry.
    normal,_=field(20,BASE.mesh)
    # Keep one voltage and stable run IDs across BLAS rounding differences.
    voltage=34.368638241451784
    if abs(voltage*float(normal[0])-8.)>1.e-8:
        raise ValueError('20 nm vacuum calibration changed')
    return voltage


def material_jobs(intermediate=False):
    jobs=[]
    for gap in ((20,) if intermediate else (5,80)):
        for metal in (tuple(MATERIALS) if intermediate else METALS):
            for law in LAWS:
                if intermediate:
                    j=dict(gap_nm=gap,nominal_first_ring_v_nm=8.,voltage_v=intermediate_voltage(),
                           law=law,controls=asdict(BASE),bias_log_offset=0.,study='new_gap',level='base')
                    j['run_id']=job_id(j)
                else:
                    j=make_job(gap,8.,law,BASE,study='uniform_metal')
                j.update(method='gauss',metal=metal,phi_ev=MATERIALS[metal])
                # B.1 IDs assumed one material. Include phi to avoid collisions.
                j['run_id']=sha256(f"{j['run_id']}/{metal}/{j['phi_ev']}".encode()).hexdigest()[:20]
                jobs.append(j)
    return jobs


def simulate(j):
    model=UniformTip(j['gap_nm'],j['phi_ev'])
    row=model.paired_full(j)
    row['phi_ev']=model.phi
    if row['status']=='ok':
        row.update(max_moment_residual=model.moment_error,
                   normalized_arc_nodes=model.nodes.tolist())
    return row


def metals(out,workers,intermediate=False):
    out.mkdir(parents=True,exist_ok=True)
    os.environ['EV06D_NATIVE']=str(build_fast(out))
    rows=[]
    rev=revision(True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for r in pool.map(simulate,material_jobs(intermediate)):
            r['revision']=rev
            atomic_json(out/(r['run_id']+'.json'),r)
            rows.append(r)
            print(r['gap_nm'],r['metal'],r['law'],r['status'],flush=True)
    write(out/'runs.csv',rows)
