"""EV-06A: exact planar cold-beam Poisson; EV-06B: frozen-path tip response."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import brentq

from ev02 import GAPS
from ev03 import LEVELS,crossings,write_csv
from ev03_reference import Q
from ev05 import CONTACT,R_SHANK
from ev05_curve import LAWS
from ev06_planar import solve_planar,child_langmuir,profile_x,transport_ratio
from ev06_tip import Model

# Same project material work functions: W 4.50 eV (Li et al., Fig.3);
# W 4.55 eV, Mo 4.60 eV, Pt 5.65 eV, Michaelson (1977), Table III.
PHIS={'W_Li':4.5,'W':4.55,'Mo':4.60,'Pt':5.65}
PLANAR_LAWS=('fn','planar_mg','energy_resolved')
TOL=(.01,.05,.10)
# Restrict the planar sweep to V <= 5 kV (eV/mc² < 0.01).
PLANAR_GAPS=(5,10,20,50,80,100,500,1000,5000,10000)


def planar(out,engine):
    rows=[];boundary=[];batch=[];refs=[];domains=[]
    for material,phi in PHIS.items():
        for gap in PLANAR_GAPS:
            end=min(8.,5000/gap)
            domains.append(dict(material=material,gap_nm=gap,lo_v_nm=1.,hi_v_nm=end,
                                status="no_nonrelativistic_scan" if end<1 else "single_point" if end==1 else "ok"))
            if end<1:
                continue
            fields=np.linspace(1.,end,round((end-1)/.05)+1)
            for law in PLANAR_LAWS:
                local=[]
                for f in fields:
                    if 4*Q*f/phi**2>=1:
                        continue
                    a=solve_planar(f*gap,gap,phi,law)
                    row=dict(engine=engine,material=material,phi_ev=phi,gap_nm=gap,law=law,field_v_nm=f,
                             voltage_v=f*gap,**a)
                    rows.append(row);local.append(row)
                    if law in ('fn','planar_mg'):
                        batch.append((len(batch),1 if law=='fn' else 2,f*gap,gap*1e-9,phi))
                        refs.append((a['field_deficit'],a['log_laplace'],a['log_poisson']))
                if not local:
                    continue
                # Refine every scanned tolerance crossing. Include passing and
                # failing intervals, including scans with no crossing.
                for tol in TOL:
                    def err(f):
                        return solve_planar(f*gap,gap,phi,law)['relative_error']-tol
                    xs=[local[0]['field_v_nm']]
                    for a,b in zip(local,local[1:]):
                        fa=a['relative_error']-tol;fb=b['relative_error']-tol
                        if fa==0:
                            xs.append(a['field_v_nm'])
                        elif fa*fb<0:
                            xs.append(brentq(err,a['field_v_nm'],b['field_v_nm'],xtol=1e-9))
                    xs.append(local[-1]['field_v_nm'])
                    xs=sorted(set(xs))
                    if len(xs)==1:
                        boundary.append(dict(material=material,law=law,gap_nm=gap,tolerance_pct=tol*100,
                                             lo_v_nm=xs[0],hi_v_nm=xs[0],passes=err(xs[0])<=0))
                    for lo,hi in zip(xs,xs[1:]):
                        boundary.append(dict(material=material,law=law,gap_nm=gap,tolerance_pct=tol*100,
                                             lo_v_nm=lo,hi_v_nm=hi,passes=err((lo+hi)/2)<=0))
    if engine=='fortran':
        path=out/'planar-input.txt';answer=out/'planar-results.txt'
        np.savetxt(path,batch,fmt=('%d','%d','%.17g','%.17g','%.17g'))
        subprocess.run(['fpm','run','--profile','release','--example','ev06','--',
                        str(path.resolve()),str(answer.resolve())],check=True)
        a=np.loadtxt(answer,ndmin=2);b=np.array(refs)
        if a.shape!=(len(b),5) or not np.array_equal(a[:,0],np.arange(len(b))) or np.any(a[:,1]!=0):
            raise ValueError('Fortran planar batch status/identity mismatch')
        # Different angular rules for MG; compare logs in absolute terms.
        np.testing.assert_allclose(a[:,2],b[:,0],rtol=3e-4,atol=2e-9)
        np.testing.assert_allclose(a[:,3:],b[:,1:],rtol=0,atol=2e-5)
    write_csv(out/'planar.csv',rows);write_csv(out/'boundaries.csv',boundary);write_csv(out/'planar-domain.csv',domains)
    # Exact imposed-current potentials for independent transport checks.
    u=np.linspace(0,1,101)
    profiles=[dict(theta=t,x_over_d=x,potential_over_v=y,j_over_cl=transport_ratio(t))
              for t in (0.,.25,.5,.75,1.) for x,y in zip(profile_x(u,t),u)]
    write_csv(out/'profiles.csv',profiles)


def controls():
    with Path('experiments/ev05/operating.csv').open() as f:
        return {(int(r['gap_nm']),int(r['mesh']),float(r['target_na']),r['law']):float(r['predicted_na'])
                for r in csv.DictReader(f) if r['scenario']=='contact_shank' and r['status']=='ok'}


FIELDS=('poisson_na','vacuum_v','field_v_nm','field_deficit','path_potential_deficit',
        'charge_electrons','charge_residual','current_residual','uncovered_fraction','initial_na','flight_fs_max')


def tip(out,refine=False):
    previous=controls();rows=[];models=[]
    grids=[(g,64,12,16,.16,.12,'base',tuple(LEVELS)) for g in GAPS]
    if refine:
        # Finer geometry, source grouping, residence-time quadrature and
        # shorter launch/softening scales, tested at both gap extremes.
        grids += [(g,128,24,32,.08,.06,'refined',(10,50)) for g in (5,80)]
    groups=crossings(Path('experiments/ev01/summary.csv'))
    for gap,n,bins,segments,launch,soft,label,levels in grids:
        print(f'EV-06B: gap={gap} nm, {label}, n={n}, trajectories={bins}',flush=True)
        m=Model(gap,n,bins,segments,launch,soft)
        models.append(dict(gap_nm=gap,mesh=n,resolution=label,groups=bins,segments=segments,launch_nm=launch,soft_nm=soft,
                           failed_groups=';'.join(map(str,m.paths.failures)),energy_error_v_at_1v=m.paths.energy_error,
                           boundary_residual_v_per_e=m.boundary_residual,flight_fs_at_1v_min=min(m.paths.flight_fs_at_1v),
                           flight_fs_at_1v_max=max(m.paths.flight_fs_at_1v)))
        for v,target in zip(groups[gap],LEVELS):
            if target not in levels:
                continue
            for law in LAWS:
                result=m.solve(law,v)
                pr=m.prescribed(law,v-CONTACT-R_SHANK*target*1e-9,target)
                ev05=previous[gap,n,target,law]
                row=dict(gap_nm=gap,mesh=n,resolution=label,law=law,terminal_v=v,target_na=target,laplace_circuit_na=ev05,
                         status=result['status'],iterations=result['iterations'],
                         **{k:result.get(k,np.nan) for k in FIELDS},**pr)
                row['ratio_poisson_to_target']=row['poisson_na']/target
                row['ratio_poisson_to_laplace']=row['poisson_na']/ev05
                rows.append(row)
                print(f'  {target:g} nA {law}: {row["status"]}, I={row["poisson_na"]:.3g} nA',flush=True)
        write_csv(out/'nanogap.csv',rows);write_csv(out/'trajectory-checks.csv',models)


def plot(out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    def read(name):
        with (out/name).open() as f:return list(csv.DictReader(f))
    p=read('planar.csv');rows=read('nanogap.csv')
    summary=[]
    for law in LAWS:
        a=[r for r in rows if r['resolution']=='base' and r['law']==law]
        resolved=[r for r in a if r['status']=='ok']
        ratios=np.array([float(r['ratio_poisson_to_laplace']) for r in resolved])
        target=np.array([float(r['ratio_poisson_to_target']) for r in resolved])
        prev=np.array([float(r['laplace_circuit_na'])/float(r['target_na']) for r in resolved])
        summary.append(dict(law=law,points=len(a),weak_gate_resolved=len(resolved),
                            median_laplace_to_target=np.median(prev) if len(prev) else np.nan,
                            median_poisson_to_target=np.median(target) if len(target) else np.nan,
                            min_poisson_to_target=min(target,default=np.nan),
                            max_poisson_to_target=max(target,default=np.nan),
                            median_poisson_to_laplace=np.median(ratios) if len(ratios) else np.nan,
                            passing_5pct=sum(abs(1/ratios-1)<=.05),
                            max_prescribed_apex_deficit=max(float(r['target_prescribed_apex_deficit']) for r in a)))
    write_csv(out/'summary.csv',summary)
    refinements=[]
    base={(r['gap_nm'],r['target_na'],r['law']):r for r in rows if r['resolution']=='base'}
    for r in rows:
        if r['resolution']!='refined':continue
        b=base[r['gap_nm'],r['target_na'],r['law']]
        refinements.append(dict(gap_nm=r['gap_nm'],target_na=r['target_na'],law=r['law'],
                                base_status=b['status'],refined_status=r['status'],
                                current_relative_change=(float(b['poisson_na'])/float(r['poisson_na'])-1)
                                if b['status']=='ok' and r['status']=='ok' else np.nan,
                                prescribed_deficit_base=float(b['target_prescribed_apex_deficit']),
                                prescribed_deficit_refined=float(r['target_prescribed_apex_deficit'])))
    if refinements:write_csv(out/'refinement.csv',refinements)

    fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
    for gap in (5,20,80,500,1000):
        a=[r for r in p if r['material']=='W_Li' and r['law']=='planar_mg' and int(r['gap_nm'])==gap]
        x=[float(r['field_v_nm']) for r in a];y=[100*max(float(r['relative_error']),1e-12) for r in a]
        ax[0].plot(x,y,label=f'{gap} nm')
    for tol in (1,5,10):ax[0].axhline(tol,color='gray',ls=':',lw=.8)
    ax[0].set(xlabel='Nominal planar field (V/nm)',ylabel='Current overestimate (%)',yscale='log',title='Exact planar transport · W, MG')
    ax[0].legend(frameon=False)
    for law in PLANAR_LAWS:
        a=[r for r in p if r['material']=='W_Li' and r['law']==law and int(r['gap_nm'])==80]
        ax[1].plot([float(r['field_v_nm']) for r in a],[100*max(float(r['relative_error']),1e-12) for r in a],label=law.replace('_',' '))
    for tol in (1,5,10):ax[1].axhline(tol,color='gray',ls=':',lw=.8)
    ax[1].set(xlabel='Nominal planar field (V/nm)',ylabel='Current overestimate (%)',yscale='log',title='Exact planar transport · 80 nm')
    ax[1].legend(frameon=False)
    for a in ax:a.grid(alpha=.2)
    fig.savefig(out/'planar.png',dpi=150);plt.close(fig)

    fig,ax=plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
    for law in LAWS:
        a=[r for r in rows if r['resolution']=='base' and r['law']==law and float(r['target_na'])==10]
        x=[int(r['gap_nm']) for r in a]
        vals=[float(r['ratio_poisson_to_laplace']) if r['status']=='ok' else np.nan for r in a]
        ax[0].plot(x,vals,'o-',label=law.replace('_',' '))
        vals=[float(r['ratio_poisson_to_target']) if r['status']=='ok' else np.nan for r in a]
        ax[1].plot(x,vals,'o-',label=law.replace('_',' '))
    ax[0].axhline(1,ls=':',color='gray');ax[1].axhline(1,ls=':',color='gray')
    ax[0].set(ylabel='Poisson / EV-05 Laplace current',title='Fixed-path Poisson response · 10 nA')
    ax[1].set(ylabel='Poisson current / measured target',title='Remaining disagreement · 10 nA',yscale='log')
    for a in ax:
        a.set_xscale('log');a.set_xticks(GAPS,labels=[str(g) for g in GAPS]);a.set_xlabel('Gap (nm)');a.grid(alpha=.2);a.legend(frameon=False)
    fig.savefig(out/'nanogap.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
    for target in LEVELS:
        a=[r for r in rows if r['resolution']=='base' and r['law']=='energy_resolved' and float(r['target_na'])==target]
        x=[int(r['gap_nm']) for r in a]
        ax[0].plot(x,[float(r['target_prescribed_charge_electrons']) for r in a],'o-',label=f'{target:g} nA prescribed')
        ax[1].plot(x,[100*float(r['target_prescribed_apex_deficit']) for r in a],'o-',label=f'{target:g} nA prescribed')
    ax[0].axhline(1,color='gray',ls=':',label='One electron (mean count)')
    ax[0].set(ylabel='Mean electrons in represented paths',yscale='log',title='Charge if measured current is prescribed')
    ax[1].set(ylabel='Apex field reduction (%)',yscale='log',title='First Poisson response at measured current')
    for a in ax:
        a.set_xscale('log');a.set_xticks(GAPS,labels=[str(g) for g in GAPS]);a.set_xlabel('Gap (nm)');a.grid(alpha=.2);a.legend(frameon=False)
    fig.savefig(out/'charge-diagnostic.png',dpi=150);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/ev06'))
    parser.add_argument('--engine',choices=('fortran','reference'),default='fortran')
    parser.add_argument('--refine',action='store_true',help='Also run targeted finer BEM/path/launch controls')
    parser.add_argument('--part',choices=('all','planar','tip','plots'),default='all')
    args=parser.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=True)
    if args.part in ('all','planar'):planar(out,args.engine)
    if args.part in ('all','tip'):tip(out,args.refine)
    if args.part in ('all','plots'):plot(out)


if __name__=='__main__':
    main()
