"""EV-07: uniform work function and active-area inverse diagnostics.

At each *measured* current I*, set Vvac=Vapp-contact-R*I*. Solve Poisson
with flux normalized to I* and fixed ballistic paths, then calculate the
unmasked emission and the fraction needed to make it exactly I*. This
does NOT equal the forward predicted current of an unmasked tip.
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ev02 import GAPS
from ev03 import LEVELS,write_csv
from ev04_barrier import BarrierDomain
from ev05 import CONTACT,R_SHANK,WORK_AU_EV
from ev05_curve import LAWS
from ev06_tip import Model
from ev06d import ROOT,preceding

# Representative clean low-index W plane work functions (eV):
# Derry, Kern & Worth, JVST A 33, 060801 (2015), doi:10.1116/1.4934685;
# values reproduced in Table I of doi:10.1149/1945-7111/ae0553:
# (111) 4.44 +/-0.03, (100) 4.70 +/-0.06, (110) 5.44 +/-0.14.
# Uniformly assigning each value to the whole sphere-on-cone is a sensitivity
# control, NOT a crystallographic facet map or measurement of the actual tip.
# Baseline 4.50 and Au 5.10 from Li et al. 2025, doi:10.1038/s41467-025-60607-6.
CASES={
    'baseline':(4.50,'coupled'),
    'w111':(4.44,'coupled'),
    'w100':(4.70,'coupled'),
    'w110':(5.44,'coupled'),
    'w110_fixed_contact':(5.44,'fixed'),
    # Illustrative high barrier only; not a measured work function of tungsten.
    'stress_6ev':(6.00,'coupled'),
}
FIELDS=('vacuum_v','unmasked_at_target_na','required_fraction','charge_electrons',
        'apex_deficit','charge_residual','uncovered_fraction','iterations')


def contact(phi,mode):
    if mode=='fixed':
        return CONTACT
    if mode=='coupled':
        return WORK_AU_EV-phi
    raise ValueError('Unknown contact convention')


class WorkFunctionModel(Model):
    """Reuse EV-06B geometry and supply code, parameterize only uniform phi."""
    def local_at(self,law,v,q,phi):
        s=self.s;n=self.n
        f=v*s.field[:3*n]-(self.induced@q)[:3*n]
        return self.local_fields(law,f,lambda:v*self.unit[:,1:]+
                                 (self.profile_response@q).reshape(n,-1),phi=phi)

    def conditioned(self,law,applied,target,phi,mode='coupled',limit=12):
        # At a hypothetical matching point the series loss is R_s I*, not
        # R_s times the overpredicting unmasked emission. Contact is either
        # held fixed as an ablation or linked to the uniform work function.
        v=applied-contact(phi,mode)-R_SHANK*target*1e-9
        if not np.all(np.isfinite([v,target,phi])) or min(v,target,phi)<=0:
            return dict(status='invalid_input',iterations=0)
        q=np.zeros(len(self.paths.r))
        last=np.inf;mixing=1.
        for k in range(limit):
            try:
                group,flank,f=self.local_at(law,v,q,phi)
                total=float(group.sum()+flank)
                if not np.isfinite(total) or total<=0:
                    raise BarrierDomain('invalid_unmasked_current')
                missing=flank+(group[list(self.paths.failures)].sum() if self.paths.failures else 0.)
                if missing/total>.005:
                    raise BarrierDomain('uncovered_transport_flux')
                # Uniform fractional coverage multiplies every local current.
                # Normalize the SHAPE to I* before transporting the beam.
                fraction=target/total
                wanted,dt,_=self.deposit(v,q,group*fraction)
                err=float(np.linalg.norm(wanted-q,1)/max(wanted.sum(),1e-30))
            except BarrierDomain as ex:
                return dict(status=str(ex),iterations=k+1)
            if err<2e-5:
                return dict(status='ok',iterations=k+1,vacuum_v=v,
                            unmasked_at_target_na=total,required_fraction=fraction,
                            charge_electrons=float(wanted.sum()),
                            apex_deficit=float(1-f[0]/(v*self.s.field[0])),
                            charge_residual=err,uncovered_fraction=missing/total)
            # Weak measured-current screening normally converges in two
            # evaluations; damp only if the nonlinear residual increases.
            if err>last*1.1:
                mixing=max(.15,mixing*.5)
            q=(1-mixing)*q+mixing*wanted
            last=err
        return dict(status='unconverged',iterations=limit)

    def local(self,law,v,q):
        # Forward decorator leaves base Model.solve and circuit unchanged.
        return self.local_at(law,v,q,self.phi)

    def forward(self,law,applied,phi,mode):
        self.phi=phi
        return self.solve(law,applied,delta=contact(phi,mode))


def moving_refs():
    # Keep the original 10 nA EV-06D reference and the expanded validation
    # reference if available; missing rows remain blank rather than inferred.
    refs={}
    for path in (ROOT/'experiments/ev06d/nanogap.csv',
                 ROOT/'experiments/ev06d/validation/nanogap.csv'):
        if path.exists():
            with path.open() as f:
                for r in csv.DictReader(f):
                    if r['resolution']=='base' and r['status']=='ok':
                        refs[int(r['gap_nm']),float(r['target_na']),r['law']]=float(r['poisson_na'])
    return refs


def inverse(model,law,v,target,mode='coupled'):
    """Locate a uniform-phi root only across valid sampled intervals.

    Scan deliberately beyond clean W, label hypothetical values. A masked
    barrier domain never counts as a root; do not extrapolate or claim a
    global no-root result beyond the scanned valid interval.
    """
    grid=[4.44,4.5,4.7,5.44,6.,6.5,7.,7.5,8.,8.5,9.,9.5,10.]
    last=None
    for phi in grid:
        a=model.conditioned(law,v,target,phi,mode)
        if a['status']!='ok':
            last=None
            continue
        y=np.log(a['unmasked_at_target_na']/target)
        if abs(y)<1e-8:
            return dict(inverse_status='root',required_phi_ev=phi,lower_phi_ev=phi,upper_phi_ev=phi)
        if last and y*last[1]<0:
            def f(x):
                b=model.conditioned(law,v,target,x,mode)
                if b['status']!='ok':
                    raise BarrierDomain(b['status'])
                return np.log(b['unmasked_at_target_na']/target)
            try:
                root=brentq(f,last[0],phi,xtol=1e-4)
            except BarrierDomain:
                return dict(inverse_status='unresolved_inside_bracket',required_phi_ev=np.nan,
                            lower_phi_ev=last[0],upper_phi_ev=phi)
            return dict(inverse_status='root',required_phi_ev=root,lower_phi_ev=last[0],upper_phi_ev=phi)
        last=(phi,y)
    return dict(inverse_status='no_bracket_in_valid_scan',required_phi_ev=np.nan,
                lower_phi_ev=np.nan,upper_phi_ev=np.nan)


def run_job(job):
    gap,levels,cases,do_inverse,do_forward=job
    old=preceding();moving=moving_refs()
    m=WorkFunctionModel(gap,64,12,16,.16,.12)
    rows=[];roots=[]
    for target in levels:
        for name in cases:
            phi,mode=CASES[name]
            for law in LAWS:
                p=old[gap,64,target,law]
                v=float(p['terminal_v'])
                a=m.conditioned(law,v,target,phi,mode)
                row=dict(gap_nm=gap,target_na=target,law=law,scenario=name,phi_ev=phi,
                         contact_mode=mode,contact_v=contact(phi,mode),terminal_v=v,
                         status=a['status'],**{k:a.get(k,np.nan) for k in FIELDS},
                         ev05_reference_na=float(p['laplace_circuit_na']),
                         ev06b_reference_na=float(p['poisson_na']),
                         ev06d_reference_na=moving.get((gap,target,law),np.nan),
                         forward_status='not_requested',forward_na=np.nan)
                if do_forward and name in ('baseline','w110','w110_fixed_contact'):
                    b=m.forward(law,v,phi,mode)
                    row['forward_status']=b['status'];row['forward_na']=b.get('poisson_na',np.nan)
                rows.append(row)
                print(f'EV-07 {gap} nm, {target:g} nA, {name}, {law}: '
                      f'{a["status"]}, f={row["required_fraction"]:.5g}',flush=True)
        if do_inverse:
            for law in LAWS:
                v=float(old[gap,64,target,law]['terminal_v'])
                roots.append(dict(gap_nm=gap,target_na=target,law=law,contact_mode='coupled',
                                  **inverse(m,law,v,target)))
    return rows,roots


def summarize(rows,out):
    summaries=[]
    for name in CASES:
        for law in LAWS:
            a=[r for r in rows if r['scenario']==name and r['law']==law]
            if not a:continue
            ok=[r for r in a if r['status']=='ok']
            frac=np.array([r['required_fraction'] for r in ok])
            summaries.append(dict(scenario=name,law=law,points=len(a),resolved=len(ok),
                median_unmasked_to_target=np.median(1/frac) if len(frac) else np.nan,
                median_required_fraction=np.median(frac) if len(frac) else np.nan,
                min_required_fraction=min(frac,default=np.nan),max_required_fraction=max(frac,default=np.nan),
                all_fraction_le_one=bool(len(ok)==len(a) and np.all(frac<=1)),
                max_apex_deficit=max((r['apex_deficit'] for r in ok),default=np.nan)))
    write_csv(out/'summary.csv',summaries)


def plot(rows,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    target=10 if any(r['target_na']==10 for r in rows) else rows[0]['target_na']
    fig,ax=plt.subplots(1,3,figsize=(13,4.5),layout='constrained',sharey=True)
    for a,law in zip(ax,LAWS):
        for name in CASES:
            rr=sorted([r for r in rows if r['target_na']==target and r['law']==law and
                       r['scenario']==name and r['status']=='ok'],key=lambda r:r['gap_nm'])
            if rr:
                display={'baseline':'4.50 eV, coupled','w111':'W(111), coupled','w100':'W(100), coupled',
                         'w110':'W(110), coupled','w110_fixed_contact':'W(110), fixed contact',
                         'stress_6ev':'6 eV stress, coupled'}
                a.plot([r['gap_nm'] for r in rr],[100*r['required_fraction'] for r in rr],'o-',label=display[name])
        a.axhline(100,color='gray',ls=':');a.set(xscale='log',yscale='log',xlabel='Gap (nm)',
            title=law.replace('_',' '));a.set_xticks(GAPS,labels=[str(g) for g in GAPS]);a.grid(alpha=.2)
    ax[0].set_ylabel('Required uniform active fraction (%)')
    ax[-1].legend(frameon=False,fontsize=8,loc='upper right',bbox_to_anchor=(1,.92))
    fig.suptitle(f'Target-conditioned Poisson · measured {target:g} nA')
    fig.savefig(out/'active-fraction.png',dpi=150)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gaps',type=int,nargs='+',choices=GAPS,default=list(GAPS))
    p.add_argument('--levels',type=int,nargs='+',choices=LEVELS,default=[10])
    p.add_argument('--cases',nargs='+',choices=CASES,default=list(CASES))
    p.add_argument('--inverse',action='store_true',help='Scan for uniform-phi roots for all three laws (costly)')
    p.add_argument('--forward',action='store_true',help='Also solve unconstrained fixed-path currents for baseline and W110')
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--output',type=Path,default=Path('build/ev07'))
    a=p.parse_args()
    if a.workers<1:p.error('workers must be positive')
    out=a.output;out.mkdir(parents=True,exist_ok=True)
    jobs=[(g,tuple(sorted(set(a.levels))),tuple(dict.fromkeys(a.cases)),a.inverse,a.forward)
          for g in sorted(set(a.gaps))]
    rows=[];roots=[]
    def record(data):
        new,rr=data;rows.extend(new);roots.extend(rr)
        rows.sort(key=lambda r:(r['gap_nm'],r['target_na'],list(CASES).index(r['scenario']),LAWS.index(r['law'])))
        write_csv(out/'conditioned.csv',rows)
        summarize(rows,out)
        if roots:write_csv(out/'inverse.csv',roots)
    if a.workers==1:
        for j in jobs:record(run_job(j))
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for f in as_completed([pool.submit(run_job,j) for j in jobs]):record(f.result())
    plot(rows,out)


if __name__=='__main__':
    main()
