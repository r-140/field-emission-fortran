"""EV-04C: numerical validity map of the cold tangent/exponential MG approximation."""
import argparse
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp

from ev02 import GAPS,MESHES
from ev03 import crossings,LEVELS,write_csv
from ev03_reference import PHI,Q,currents
from ev04 import cap_barrier,image_profiles
from ev04_barrier import isolated_barrier,BarrierDomain,WKB
from ev04_potential import cap_profiles
from ev04c_supply import (BAND,curved_supply,planar_supply,exact_sech_transmission)

LAWS=('tangent_exp','tangent_kemble','nonlinear_exp','nonlinear_kemble')
PHIS={'W_Li':4.5,'W':4.55,'Mo':4.60,'Pt':5.65} # match EV-02 and src/materials.f90
TOLERANCES=(.01,.05,.10)


class SupplyBatch:
    def __init__(self,out,engine):
        self.engine=engine
        self.input=out/'supply-quadrature.txt'; self.output=out/'supply-results.txt'
        self.stream=self.input.open('w') if engine=='fortran' else None
        self.values=[]

    def add(self,s):
        key=len(self.values)
        self.values.append(np.r_[s.log_mg,s.ratios])
        if self.stream is not None:
            print(key,len(s.u),len(s.tu),s.g0,s.slope,file=self.stream)
            np.savetxt(self.stream,np.column_stack((s.u,s.w,s.action)))
            np.savetxt(self.stream,np.column_stack((s.tu,s.tw)))
        return key

    def finish(self):
        reference=np.array(self.values)
        if self.stream is None:
            return reference
        self.stream.close()
        subprocess.run(['fpm','run','--profile','release','--example','ev04c','--',
                        str(self.input.resolve()),str(self.output.resolve())],check=True)
        rows=np.loadtxt(self.output,ndmin=2)
        if rows.shape!=(len(reference),6) or not np.array_equal(rows[:,0],np.arange(len(reference))):
            raise ValueError('Supply batch identity mismatch')
        np.testing.assert_allclose(rows[:,1:],reference,rtol=1e-10,atol=1e-10)
        return rows[:,1:]


def diagnostics(s):
    return dict(g0=s.g0,derivative_per_ev=s.slope,band_ev=s.band_ev,cutoff_ev=s.cutoff_ev,
                tail_bound_relative=s.tail_bound)


def map_planar(batch):
    pending=[]
    for metal,phi in PHIS.items():
        # Matched scaled field, up to 0.999 of barrier suppression, no crossing the top.
        for f in np.linspace(.01,.999,200):
            field=f*phi**2/(4*Q)
            s=planar_supply(field,phi)
            small=planar_supply(field,phi,band=5.)
            pending.append(dict(material=metal,phi_ev=phi,field_v_nm=field,scaled_field=f,
                                **diagnostics(s),key=batch.add(s),small_key=batch.add(small)))
    return pending


def map_sphere(batch):
    pending=[]
    for radius in (2.,4.,8.,16.,50.,100.,1000.):
        for field in np.arange(3.,10.01,.25):
            barrier,xmax=isolated_barrier(field,radius,'both')
            # Extend the analytic radial domain; unlike a numerical BEM profile,
            # the spherical potential is defined at every x>0. The continuum
            # threshold FR-phi is reflected in the available energy range.
            xmax=max(xmax,100*radius)
            record=dict(radius_nm=radius,phi_ev=PHI,field_v_nm=field,scaled_field=4*Q*field/PHI**2)
            try:
                s=curved_supply(field,PHI,barrier,xmax)
                small=curved_supply(field,PHI,barrier,xmax,band=5.)
                pending.append(dict(**record,**diagnostics(s),key=batch.add(s),small_key=batch.add(small),status='ok'))
            except BarrierDomain as exc:
                pending.append(dict(**record,g0=np.nan,derivative_per_ev=np.nan,band_ev=BAND,cutoff_ev=np.nan,
                                    tail_bound_relative=np.nan,key=None,small_key=None,status=str(exc)))
    return pending


def collect_cap(batch):
    groups=crossings(Path('experiments/ev01/summary.csv'))
    pending=[]
    for gap,volts in groups.items():
        for n in MESHES:
            print(f'EV-04C: gap {gap} nm, {n} cap panels',flush=True)
            s,x,drop,profiles=cap_profiles(gap,n)
            images=image_profiles(s,x,n,gap)
            for v,target in zip(volts,LEVELS):
                keys=[]; failure=''; tail=0.; apex_g=np.nan
                # Preserve EV-04B's planar flank contribution and common SN mask.
                flank=currents(v,s.field[n:3*n],s.area[n:3*n])[1]
                if 4*Q*v*s.field[:3*n].max()/PHI**2>=1:
                    failure='planar_common_domain_suppressed'
                else:
                    for j in range(n):
                        field=v*s.field[j]
                        barrier=cap_barrier('both_anode',field,v,profiles[j],images[j])
                        try:
                            result=curved_supply(field,PHI,barrier,x[j,-1])
                        except BarrierDomain as exc:
                            failure=f'panel {j}: {exc}'
                            break
                        keys.append(batch.add(result)); tail=max(tail,result.tail_bound)
                        if j==0:
                            apex_g=result.g0
                pending.append(dict(gap_nm=gap,mesh=n,voltage_v=v,target_na=target,keys=keys,
                                    area=s.area[:n].copy(),flank_na=flank,apex_g=apex_g,
                                    tail_bound_relative=tail if not failure else np.nan,status=failure or 'ok'))
    return pending


def local_rows(rows,terms,engine):
    out=[]
    for row in rows:
        data=dict(engine=engine,**{k:v for k,v in row.items() if k not in ('key','small_key')})
        if row['key'] is None:
            data.update(log_mg_a_m2=np.nan,**{f'ratio_{law}':np.nan for law in LAWS},
                        mg_relative_error_pct=np.nan,transmission_form_pct=np.nan,
                        energy_linearization_pct=np.nan,band_5_to_10_pct=np.nan,pass_5pct='unresolved')
        else:
            values=terms[row['key']]; r=values[1:]; small=terms[row['small_key'],4]
            # Signed errors relative to complete energy-integral Kemble reference.
            # Denominators kept separate for individual approximation effects.
            data.update(log_mg_a_m2=values[0],**{f'ratio_{law}':q for law,q in zip(LAWS,r)},
                        mg_relative_error_pct=100*(1/r[3]-1),
                        transmission_form_pct=100*(r[2]/r[3]-1),
                        energy_linearization_pct=100*(r[1]/r[3]-1),
                        band_5_to_10_pct=100*(small/r[3]-1),
                        pass_5pct='yes' if abs(1/r[3]-1)<=.05 else 'no')
        out.append(data)
    return out


def surface_rows(rows,terms,engine):
    out=[]
    for row in rows:
        data=dict(engine=engine,**{k:v for k,v in row.items() if k not in ('keys','area')})
        if row['status']!='ok':
            data.update(mg_na=np.nan,**{f'{law}_na':np.nan for law in LAWS},
                        mg_relative_error_pct=np.nan,reference_over_target=np.nan)
        else:
            local=terms[row['keys']]
            # Same EV-04 cap surface midpoint integral; add the unchanged flank to each.
            # Areas are nm²: multiplying J in A/m² by 1e-18 and converting
            # amperes to nA contributes a single factor 1e-9.
            ring=local[:,0]+np.log(row['area'])-9*np.log(10.)
            cap=np.exp(logsumexp(ring))
            mg=cap+row['flank_na']
            total=np.exp(logsumexp(ring[:,None]+np.log(local[:,1:]),axis=0))+row['flank_na']
            data.update(mg_na=mg,**{f'{law}_na':q for law,q in zip(LAWS,total)},
                        mg_relative_error_pct=100*(mg/total[3]-1),reference_over_target=total[3]/row['target_na'])
        out.append(data)
    return out


def boundaries(planar):
    """Find every tolerance crossing in the scanned interval; do not assume monotonicity."""
    out=[]
    for metal,phi in PHIS.items():
        rows=[r for r in planar if r['material']==metal]
        for tol in TOLERANCES:
            def error(f):
                r=planar_supply(f*phi**2/(4*Q),phi).ratios[3]
                return abs(1/r-1)-tol
            xs=[rows[0]['scaled_field']]; flags=[]
            for a,b in zip(rows,rows[1:]):
                x,y=a['scaled_field'],b['scaled_field']
                fa=abs(a['mg_relative_error_pct'])/100-tol
                fb=abs(b['mg_relative_error_pct'])/100-tol
                if fa==0:
                    xs.append(x)
                elif fa*fb<0:
                    xs.append(brentq(error,x,y,xtol=1e-10))
            xs.append(rows[-1]['scaled_field'])
            xs=sorted(set(xs))
            for lo,hi in zip(xs,xs[1:]):
                flags.append(dict(material=metal,phi_ev=phi,tolerance_pct=100*tol,
                                  f_lo=lo,f_hi=hi,field_lo_v_nm=lo*phi**2/(4*Q),
                                  field_hi_v_nm=hi*phi**2/(4*Q),passes=error((lo+hi)/2)<=0,
                                  lower_scan_edge=lo==xs[0],upper_scan_edge=hi==xs[-1]))
            out.extend(flags)
    return out


def smooth_benchmark():
    rows=[]
    # Exact inverted parabola at the top: G=0 and T=1/2, not exp(-G)=1.
    for g in (0.,.1,.5,1.,2.,3.,5.,10.):
        rows.append(dict(barrier='inverted_parabola',width_nm=np.nan,energy_ev=np.nan,action=g,exact=1/(1+np.exp(g)),
                         exponential=np.exp(-g),kemble=1/(1+np.exp(g))))
    # Independently solvable smooth sech² barrier, energies below or at the top.
    height=1.0
    for a in (.1,.25,.5,1.):
        for e in (.1,.5,.9,.99,1.):
            g=np.pi*WKB*a*(np.sqrt(height)-np.sqrt(e))
            rows.append(dict(barrier='sech2',width_nm=a,energy_ev=e,action=g,exact=exact_sech_transmission(e,height,a),
                             exponential=np.exp(-g),kemble=1/(1+np.exp(g))))
    return rows


def plot(planar,sphere,surface,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
    ax=axes[0]
    for metal in PHIS:
        rows=[r for r in planar if r['material']==metal]
        ax.plot([r['scaled_field'] for r in rows],[r['mg_relative_error_pct'] for r in rows],label=metal)
    for tol in (1,5,10): ax.axhline(tol,color='gray',ls=':',lw=.8)
    ax.set(xlabel='Scaled field f = 4QF/φ²',ylabel='MG relative error (%)',title='Planar barrier, numerical Kemble integral as reference')
    ax.legend(frameon=False); ax.grid(alpha=.2)
    ax=axes[1]
    for radius in (2.,4.,8.,16.,50.,1000.):
        rows=[r for r in sphere if r['radius_nm']==radius]
        ax.plot([r['field_v_nm'] for r in rows],[r['mg_relative_error_pct'] for r in rows],label=f'{radius:g} nm')
    for tol in (1,5,10): ax.axhline(tol,color='gray',ls=':',lw=.8)
    ax.set(xlabel='Local field (V/nm)',ylabel='Curved MG relative error (%)',title='Isolated sphere, φ = 4.5 eV')
    ax.legend(frameon=False,ncol=2); ax.grid(alpha=.2)
    fig.suptitle('EV-04C / Error of tangent exponential current, not exact scattering error',weight='bold')
    fig.savefig(out/'validity.png',dpi=155); plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
    rows=[r for r in surface if r['mesh']==128 and r['target_na']==10]
    for law,label in zip(LAWS,('Tangent exponential','Tangent Kemble','Full action exponential','Full action Kemble')):
        axes[0].plot([r['gap_nm'] for r in rows],[r[f'{law}_na']/r['mg_na'] for r in rows],'o-',label=label)
    axes[0].axhline(1,color='gray',ls=':',lw=1)
    axes[0].set(ylabel='Current / EV-04B curved MG',title='Separate approximations at the 10 nA crossing')
    axes[0].legend(frameon=False,fontsize=8)
    for target in LEVELS:
        rows=[r for r in surface if r['mesh']==128 and r['target_na']==target]
        axes[1].plot([r['gap_nm'] for r in rows],[r['reference_over_target'] for r in rows],'o-',label=f'{target} nA target')
    axes[1].axhline(1,color='gray',ls=':',lw=1)
    axes[1].set(yscale='log',ylabel='Numerical Kemble current / target',title='Remaining disagreement with experiment')
    axes[1].legend(frameon=False,fontsize=8)
    for ax in axes:
        ax.set(xscale='log',xlabel='Gap (nm)'); ax.set_xticks(GAPS,labels=[str(g) for g in GAPS]); ax.grid(alpha=.2)
    fig.savefig(out/'nanogap.png',dpi=155); plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/ev04c'))
    parser.add_argument('--engine',choices=('fortran','reference'),default='fortran')
    args=parser.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    batch=SupplyBatch(args.output,args.engine)
    p=map_planar(batch); s=map_sphere(batch); t=collect_cap(batch)
    terms=batch.finish()
    p=local_rows(p,terms,args.engine); s=local_rows(s,terms,args.engine); t=surface_rows(t,terms,args.engine)
    write_csv(args.output/'planar.csv',p); write_csv(args.output/'sphere.csv',s)
    write_csv(args.output/'nanogap.csv',t); write_csv(args.output/'boundaries.csv',boundaries(p))
    write_csv(args.output/'smooth-control.csv',smooth_benchmark())
    plot(p,s,t,args.output)


if __name__=='__main__':
    main()
