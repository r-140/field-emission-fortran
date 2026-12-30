"""MV-06B: paired empty-gap and moving-charge axisymmetric calculations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os

import numpy as np

from ev03 import write_csv
from ev03_reference import FN_A, FN_B, PHI, Q
from ev04_barrier import BarrierDomain
from ev02_field import field as unit_field
from ev06d import FIELDS
from ev06d_native import build
from ev06d_transport import MovingModel, retrace


class PairedModel(MovingModel):
    """Add elementary FN without changing the existing MG/WKB implementations."""

    def local_rings(self, law, f, profile_drop, phi=PHI):
        if law != 'fn':
            return super().local_rings(law, f, profile_drop, phi)
        phi = np.broadcast_to(np.asarray(phi, dtype=float), f.shape)
        # Compare on the common SN-valid domain, even for triangular FN.
        if (np.any(~np.isfinite(phi)) or np.any(phi <= 0) or
                np.any(~np.isfinite(f)) or np.any(f <= 0) or
                np.any(4*Q*f/phi**2 >= 1)):
            raise BarrierDomain('field_outside_common_domain')
        # Elementary triangular barrier: F [V/nm] -> V/m, J [A/m²].
        # Ring area [nm²] and current conversion A -> nA give 1e-9.
        logj = np.log(FN_A/phi)+2*np.log(f*1e9)-FN_B*1e-9*phi**1.5/f
        rings = np.exp(logj)*self.s.area[:3*self.n]*1e-9
        return rings[:self.n], rings[self.n:]

    def paired(self, law, nominal, max_step=.12, tolerance=2e-4, voltage=None):
        if law not in ('fn','planar_mg'):
            raise ValueError('The fixed-vacuum pilot supports FN and planar MG only')
        # Use the same applied vacuum voltage, geometry, launch convention,
        # and emission evaluator in both branches. Disable circuit drops.
        v = nominal/self.s.field[0] if voltage is None else voltage
        row = dict(gap_nm=self.gap, mesh=self.n, groups=self.groups,
                   segments=self.segments, launch_nm=self.launch, soft_nm=self.soft,
                   rtol=self.rtol, max_step=max_step, tolerance=tolerance, law=law,
                   nominal_first_ring_v_nm=nominal, voltage_v=v, phi_ev=PHI)
        p = self.paths
        try:
            _, coeff, field, boundary = self.electrostatics(v, p.r, p.z, np.zeros(len(p.r)))
            group, flank, f = self.emission(law, coeff[:3*self.n], lambda: v*self.unit[:,1:])
            cap, cone = self.local_rings(law, f, lambda: v*self.unit[:,1:])
            # Independent empty-gap trajectories with the identical integrator.
            paths = retrace(field, self.starts, self.normals, p.flight_fs_at_1v/np.sqrt(v),
                            self.segments, outside=self.outside, rtol=self.rtol,
                            max_step=max_step, surface_drop=self.launch_surface_drop())
            lap = float(group.sum()+flank)
            if (not np.isfinite(lap) or lap <= 0 or flank/lap > .005 or
                    paths.energy_error > max(5e-5*v,1e-5)):
                raise BarrierDomain('invalid_empty_gap_comparator')
            # Axisymmetry: centroid is zero; radial second moment gives spot RMS.
            rms = lambda weights, radii: float(np.sqrt(np.average(radii**2, weights=weights)))
            row.update(laplace_na=lap, laplace_cap_na=float(group.sum()),
                       laplace_cone_na=flank, laplace_spot_rms_nm=rms(group, paths.impact_r),
                       laplace_first_ring_v_nm=float(f[0]),
                       laplace_effective_area_nm2=lap*self.s.area[0]/cap[0],
                       laplace_energy_error_v=paths.energy_error,
                       laplace_boundary_residual_v=boundary)
        except BarrierDomain as ex:
            return dict(row, status=str(ex))
        detail = {}
        # The Laplace current is a seed only; the fixed point recomputes I and paths.
        ans = self.solve(law, v, delta=0., resistance=0., initial_current=lap,
                         iteration_tolerance=tolerance, max_step=max_step, diagnostics=detail.update)
        row.update(status=ans['status'], iterations=ans['iterations'],
                   **{k:ans.get(k,np.nan) for k in FIELDS})
        if ans['status'] != 'ok':
            return row
        # The cap law is local for this pilot. Reconstruct the cap density
        # from its validated final fields; no flank paths are invented.
        fcap = detail['cap_field']
        cap, _ = self.local_rings(law, np.r_[fcap, f[self.n:]], lambda: None)
        current = ans['poisson_na']
        collected = detail['collected_na']
        row.update(poisson_cap_na=collected, poisson_cone_na=current-collected,
                   poisson_spot_rms_nm=rms(detail['groups'], detail['impact']),
                   poisson_effective_area_nm2=current*self.s.area[0]/cap[0],
                   cap_field_relative_l2=float(np.linalg.norm(f[:self.n]-fcap)/np.linalg.norm(fcap)),
                   current_error=lap/current-1,
                   field_error=float(f[0]/fcap[0]-1))
        row['spot_error']=row['laplace_spot_rms_nm']/row['poisson_spot_rms_nm']-1
        row['area_error']=row['laplace_effective_area_nm2']/row['poisson_effective_area_nm2']-1
        return row


def job(args):
    gap,n,g,seg,launch,soft,rtol,step,tol,fields=args
    model=PairedModel(gap,n,g,seg,launch,soft,rtol)
    rows=[]
    base_field=model.s.field[0] if n==32 else unit_field(gap,32)[0][0]
    for field in fields:
        for law in ('fn','planar_mg'):
            row=model.paired(law,field,step,tol,voltage=field/base_field)
            rows.append(row)
            print(gap,n,field,law,row['status'],row.get('current_error'),flush=True)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/mv06'))
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--native',action='store_true')
    parser.add_argument('--part', choices=('all','base','refined'), default='all')
    a=parser.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    if a.native:
        os.environ['EV06D_NATIVE']=str(build(a.output/'ring-field.so').resolve())
    jobs=[(gap,32,6,12,.16,.12,1e-7,.12,2e-4,(4.,6.,8.,9.))
          for gap in (5,80)]
    # Combined mesh/source, launch and softening refinement
    # at selected points; this is a sensitivity check, not an asymptotic proof.
    jobs += [(gap,64,12,16,.08,.06,5e-8,.08,1e-4,(8.,9.)) for gap in (5,80)]
    if a.part=='base': jobs=jobs[:2]
    elif a.part=='refined': jobs=jobs[2:]
    rows=[]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for data in pool.map(job,jobs):
            rows.extend(data)
    # Failed or unsupported points remain explicit with missing values.
    keys=list(dict.fromkeys(k for row in rows for k in row))
    write_csv(a.output/('tip-pairs.csv' if a.part=='all' else f'tip-{a.part}.csv'),[{k:r.get(k,'') for k in keys} for r in rows])


if __name__=='__main__':
    main()
