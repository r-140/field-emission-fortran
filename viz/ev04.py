"""EV-04: curved potential barrier controls and the 4 nm EV-02 nanogap benchmark."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import logsumexp

from ev02 import GAPS, MESHES, prepare
from ev03 import LEVELS, crossings, write_csv
from ev03_reference import PHI, Q, currents
from ev04_barrier import (BarrierDomain, isolated_barrier, planar_image, sphere_image,
                          sphere_plane_image, quadrature, reference_terms)
from ev04_potential import cap_profiles, surface
from ev02_field import panels

MODES = ('field','image','both','both_anode')
RADIUS = 4.


class ActionBatch:
    """Fortran action integration is the default; explicit Python reference otherwise."""
    def __init__(self,out,engine):
        self.engine=engine
        self.out=out
        self.input=out/'quadrature.txt'
        self.output=out/'action-terms.txt'
        self.stream=self.input.open('w') if engine=='fortran' else None
        self.values=[]

    def add(self,field,quad):
        key=len(self.values)
        terms=reference_terms(field,PHI,quad)
        self.values.append(terms)
        if self.stream is not None:
            print(key,len(quad.values),field,PHI,file=self.stream)
            np.savetxt(self.stream,np.column_stack((quad.values,quad.weights)))
        return key

    def finish(self):
        reference=np.array(self.values)
        if self.stream is None:
            return reference
        self.stream.close()
        subprocess.run(['fpm','run','--profile','release','--example','ev04','--',
                        str(self.input.resolve()),str(self.output.resolve())],check=True)
        rows=np.loadtxt(self.output,ndmin=2)
        if rows.shape!=(len(reference),4) or not np.array_equal(rows[:,0],np.arange(len(reference))):
            raise ValueError('Action batch identity mismatch')
        # Cross-language check of the weighted integrals and supply calculation.
        np.testing.assert_allclose(rows[:,1:],reference,rtol=1e-10,atol=1e-10)
        return rows[:,1:]


class PlanarBatch:
    """Leave the EV-02 current integrator unchanged; use it for the cap+flank control and flank residual."""
    def __init__(self,out,engine):
        self.engine=engine
        self.input=out/'planar-panels.txt'
        self.output=out/'planar-terms.txt'
        self.stream=self.input.open('w') if engine=='fortran' else None
        self.values=[]
        self.meta=[]

    def add(self,voltage,field,area):
        key=len(self.values)
        self.values.append(currents(voltage,field,area))
        self.meta.append((len(area),voltage))
        if self.stream is not None:
            print(key,len(area),1,file=self.stream)
            np.savetxt(self.stream,np.column_stack((field,area)))
            print(f'{voltage:.17g}',file=self.stream)
        return key

    def finish(self):
        reference=np.array(self.values)
        if self.stream is None:
            return reference
        self.stream.close()
        subprocess.run(['fpm','run','--profile','release','--example','ev02','--',
                        str(self.input.resolve()),str(self.output.resolve())],check=True)
        rows=np.loadtxt(self.output,ndmin=2)
        if (rows.shape!=(len(reference),5) or not np.array_equal(rows[:,0],np.arange(len(reference)))
                or not np.array_equal(rows[:,1:3],np.array(self.meta))):
            raise ValueError('Planar batch identity mismatch')
        # Same physics, independent SN quadrature; midpoint versus Gauss is approximate.
        np.testing.assert_allclose(rows[:,3:],reference,rtol=2e-5,atol=1e-20,equal_nan=True)
        return rows[:,3:]


def isolated(batch):
    rows=[]
    for radius in (2.,4.,8.,16.,50.,100.,1000.,1e6):
        for field in (3.,5.,8.,10.):
            ids={}
            for mode in ('planar','field','image','both'):
                barrier,xmax=isolated_barrier(field,radius,mode)
                quad=quadrature(barrier,xmax)
                key=batch.add(field,quad)
                ids[mode]=key
                rows.append(dict(radius_nm=radius,field_v_nm=field,mode=mode,key=key,
                                 inner_nm=quad.inner,outer_nm=quad.outer,maximum_ev=quad.maximum,
                                 planar_key=ids['planar']))
    return rows


def observations(args):
    if args.points is None:
        return {g:list(zip(v,LEVELS)) for g,v in crossings(args.crossings).items()}
    # Optional extension: same primary 2 nA scoring mask as EV-02 on raw measured rows.
    raw=prepare(args.points)
    return {g:list(zip(v[np.isfinite(i)&(i>=2)],i[np.isfinite(i)&(i>=2)])) for g,(v,i) in raw.items()}


def image_profiles(s,x,n,gap,*,radius=RADIUS):
    # The additional plane-induced image energy is smooth and vanishes at the
    # sphere surface. Interpolate only that residual, keeping the singular sphere term exact.
    result=[]
    for j in range(n):
        a=x[j,1:]
        residual=sphere_plane_image(a,s.nz[j],radius,gap)-sphere_image(a,radius)
        result.append(PchipInterpolator(x[j],np.r_[0.,residual],extrapolate=False))
    return result


def cap_barrier(mode,field,voltage,drop,anode,phi=PHI,*,radius=RADIUS):
    def barrier(x):
        x=np.asarray(x)
        # Compare nonlinear electrostatic potential drop with the local linear field.
        external=voltage*drop(x) if mode in ('field','both','both_anode') else field*x
        image=planar_image(x) if mode=='field' else sphere_image(x,radius)
        if mode=='both_anode':
            image=image+anode(x)
        return phi-external+image
    return barrier


def collect(groups,action,planar,samples=129):
    rows=[]
    for gap,data in groups.items():
        for n in MESHES:
            print(f'EV-04: gap {gap} nm, {n} cap panels',flush=True)
            s,x,drop,profiles=cap_profiles(gap,n,samples=samples)
            images=image_profiles(s,x,n,gap)
            exposed=slice(0,3*n)
            flank=slice(n,3*n)
            for volts,target in data:
                whole=planar.add(volts,s.field[exposed],s.area[exposed])
                tail=planar.add(volts,s.field[flank],s.area[flank])
                for mode in MODES:
                    keys=[]
                    apex=None
                    failure=''
                    if 4*Q*volts*s.field[exposed].max()/PHI**2>=1:
                        failure='planar_common_domain_suppressed'
                    else:
                        for j in range(n):
                            field=volts*s.field[j]
                            try:
                                quad=quadrature(cap_barrier(mode,field,volts,profiles[j],images[j]),x[j,-1])
                            except BarrierDomain as exc:
                                failure=f'panel {j}: {exc}'
                                break
                            key=action.add(field,quad)
                            keys.append(key)
                            if j==0:
                                apex=(quad.inner,quad.outer,quad.maximum)
                    rows.append(dict(gap_nm=gap,mesh=n,voltage_v=volts,target_na=target,mode=mode,
                                     keys=keys,area=s.area[:n].copy(),whole=whole,tail=tail,
                                     failure=failure,apex=apex,peak_field_v_nm=volts*s.field[:3*n].max()))
    return rows


def isolated_results(rows,terms,engine):
    result=[]
    for row in rows:
        g,t,lj=terms[row['key']]
        result.append(dict(engine=engine,**{k:v for k,v in row.items() if k not in ('key','planar_key')},
                           action=g,t=t,log_j_a_m2=lj,ratio_to_planar=np.exp(lj-terms[row['planar_key'],2])))
    return result


def surface_results(rows,terms,planar,engine):
    result=[]
    for row in rows:
        base_fn,base_mg=planar[row['whole']]
        _,flank_mg=planar[row['tail']]
        if row['failure']:
            current,g,t,x1,x2,maximum,minimum,low=np.full(8,np.nan)
        else:
            local=terms[row['keys']]
            # Surface midpoint rule: each local density contributes J * 2πr ds.
            # Sum in log space before converting nm² and A/m² to nA (10^-9).
            ring=local[:,2]+np.log(row['area'])-9*np.log(10.)
            cap=np.exp(logsumexp(ring))
            current=cap+flank_mg  # conical flank deliberately kept at planar MG
            g,t=local[0,:2]
            x1,x2,maximum=row['apex']
            minimum=local[:,0].min()
            # Diagnostic only: a small action is outside strong-exponential asymptotics.
            low=np.exp(logsumexp(ring[local[:,0]<3]))/cap if np.any(local[:,0]<3) else 0.
        result.append(dict(engine=engine,gap_nm=row['gap_nm'],mesh=row['mesh'],voltage_v=row['voltage_v'],
                           target_na=row['target_na'],mode=row['mode'],status=row['failure'] or 'ok',
                           peak_field_v_nm=row['peak_field_v_nm'],fn_na=base_fn,mg_na=base_mg,
                           flank_mg_na=flank_mg,flank_fraction_planar=flank_mg/base_mg if base_mg>0 else np.nan,
                           current_na=current,ratio_to_mg=current/base_mg if base_mg>0 else np.nan,
                           ratio_to_target=current/row['target_na'],apex_action=g,apex_t=t,
                           inner_nm=x1,outer_nm=x2,maximum_ev=maximum,min_cap_action=minimum,
                           cap_fraction_g_lt_3=low))
    return result


def summarize(rows):
    result=[]
    for mode in MODES:
        for gap in (None,*GAPS):
            fine=[r for r in rows if r['mesh']==128 and r['mode']==mode and (gap is None or gap==r['gap_nm'])]
            coarse={(r['gap_nm'],r['voltage_v']):r for r in rows if r['mesh']==64 and r['mode']==mode}
            valid=[r for r in fine if r['status']=='ok' and coarse[r['gap_nm'],r['voltage_v']]['status']=='ok']
            ratio=np.array([r['ratio_to_target'] for r in valid])
            base=np.array([r['ratio_to_mg'] for r in valid])
            change=[100*abs(coarse[r['gap_nm'],r['voltage_v']]['current_na']/r['current_na']-1) for r in valid]
            result.append(dict(engine=fine[0]['engine'],mode=mode,gap_nm='all' if gap is None else gap,
                               count=len(valid),expected=len(fine),median_ratio_to_mg=np.median(base) if len(base) else np.nan,
                               min_ratio_to_mg=base.min() if len(base) else np.nan,max_ratio_to_mg=base.max() if len(base) else np.nan,
                               median_ratio_to_target=np.median(ratio) if len(ratio) else np.nan,
                               rms_decades=np.sqrt(np.mean(np.log10(ratio)**2)) if len(ratio) else np.nan,
                               peak_mesh_pct=max((100*abs(coarse[r['gap_nm'],r['voltage_v']]['peak_field_v_nm']/r['peak_field_v_nm']-1) for r in valid),default=np.nan),
                               current_mesh_pct=max(change,default=np.nan),
                               max_flank_fraction=max((r['flank_fraction_planar'] for r in valid),default=np.nan),
                               max_cap_fraction_g_lt_3=max((r['cap_fraction_g_lt_3'] for r in valid),default=np.nan)))
    return result


def plot(isolated,rows,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    colors=('#bd5019','#007570','#425e9f')
    for mode,color in zip(('field','image','both'),colors):
        selected=[r for r in isolated if r['field_v_nm']==5. and r['mode']==mode]
        ax.plot([r['radius_nm'] for r in selected],[r['ratio_to_planar'] for r in selected],'.-',label=mode,color=color)
    ax.axhline(1,color='black',ls='--',lw=1)
    ax.axvline(4,color='gray',ls=':',lw=1)
    ax.set(xscale='log',yscale='log',xlabel='Sphere radius (nm)',ylabel='Current density / planar MG',title='Isolated sphere: matched F = 5 V/nm, φ = 4.5 eV')
    ax.grid(alpha=.22); ax.legend(frameon=False)
    fig.savefig(out/'sphere.png',dpi=150); plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
    labels={'field':'Nonlinear field','image':'Spherical image','both':'Both','both_anode':'Both + anode image'}
    # The 10 nA crossing is present in the default experiment; for raw points
    # choose the closest observed current to 10 nA in each gap.
    for mode in MODES:
        data=[]
        for gap in GAPS:
            selected=[r for r in rows if r['mesh']==128 and r['gap_nm']==gap and r['mode']==mode]
            data.append(min(selected,key=lambda r:abs(r['target_na']-10)))
        axes[0].plot(GAPS,[r['ratio_to_mg'] for r in data],'o-',label=labels[mode])
        axes[1].plot(GAPS,[r['ratio_to_target'] for r in data],'o-',label=labels[mode])
        if mode=='field':
            axes[1].plot(GAPS,[r['mg_na']/r['target_na'] for r in data],'k--',label='Planar MG')
            axes[1].plot(GAPS,[r['fn_na']/r['target_na'] for r in data],color='gray',ls=':',label='Planar FN')
    for ax,y in zip(axes,('Corrected current / planar MG','Predicted current / measured target')):
        ax.axhline(1,color='0.5',ls='--',lw=1); ax.set(xscale='log',yscale='log',xlabel='Anode gap (nm)',ylabel=y)
        ax.set_xticks(GAPS,labels=[str(g) for g in GAPS]); ax.grid(alpha=.22)
    axes[0].legend(frameon=False,fontsize=8); axes[1].legend(frameon=False,fontsize=8)
    fig.suptitle('EV-04 / 4 nm apex: fixed geometry and measured bias near 10 nA',weight='bold')
    fig.savefig(out/'nanogap.png',dpi=160); plt.close(fig)


def plot_barriers(out):
    """Visualize representative forbidden regions, not merely current ratios."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
    colors=dict(planar='#252525',field='#bd5019',image='#007570',both='#425e9f',both_anode='#9b4b91')
    labels=dict(planar='Planar MG',field='Nonlinear field',image='Spherical image',both='Both',both_anode='Both + anode image')
    x=np.linspace(.065,1.3,400)
    for mode in ('planar','field','image','both'):
        h,_=isolated_barrier(5.,4.,mode)
        axes[0].plot(x,h(x),color=colors[mode],label=labels[mode])
    axes[0].set_title('Fixed-potential sphere, F = 5 V/nm')
    # First fine-mesh cap panel of the actual sphere-on-cone at 5 nm gap.
    gap,n,voltage=5,128,27.492
    s=surface(*panels(n),gap)
    end=min(32.,.9*(gap-s.z[0])/s.nz[0])
    grid=np.r_[0.,np.geomspace(.04,end,129)]
    delta=s.drop(s.r[0]+s.nr[0]*grid[1:],s.z[0]+s.nz[0]*grid[1:])
    drop=PchipInterpolator(grid,np.r_[0.,delta],extrapolate=False)
    residual=sphere_plane_image(grid[1:],s.nz[0],RADIUS,gap)-sphere_image(grid[1:],RADIUS)
    image=PchipInterpolator(grid,np.r_[0.,residual],extrapolate=False)
    f=voltage*s.field[0]
    x=np.linspace(.065,.55,350)
    axes[1].plot(x,PHI-f*x+planar_image(x),color=colors['planar'],label=labels['planar'])
    for mode in MODES:
        h=cap_barrier(mode,f,voltage,drop,image)
        axes[1].plot(x,h(x),color=colors[mode],label=labels[mode],ls='--' if mode=='both_anode' else '-')
    axes[1].set_title(f'Nanogap apex, d = 5 nm, V = {voltage:.3f} V')
    for ax in axes:
        ax.axhline(0,color='gray',ls=':',lw=1)
        ax.set(xlabel='Distance along outward normal (nm)',ylabel='Barrier relative to Fermi level (eV)')
        ax.grid(alpha=.22); ax.legend(frameon=False,fontsize=8)
    fig.suptitle('EV-04 / WKB forbidden region is where the barrier is positive',weight='bold')
    fig.savefig(out/'barriers.png',dpi=155); plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--crossings',type=Path,default=Path('experiments/ev01/summary.csv'))
    parser.add_argument('--points',type=Path,help='Optional EV-01 raw CSV, use measured points >=2 nA')
    parser.add_argument('--output',type=Path,default=Path('build/ev04'))
    parser.add_argument('--engine',choices=('fortran','reference'),default='fortran')
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    action=ActionBatch(args.output,args.engine)
    planar=PlanarBatch(args.output,args.engine)
    spherical=isolated(action)
    pending=collect(observations(args),action,planar)
    terms=action.finish(); base=planar.finish()
    sphere=isolated_results(spherical,terms,args.engine)
    rows=surface_results(pending,terms,base,args.engine)
    result=summarize(rows)
    write_csv(args.output/'sphere.csv',sphere)
    write_csv(args.output/'comparison.csv',rows)
    write_csv(args.output/'summary.csv',result)
    plot(sphere,rows,args.output)
    plot_barriers(args.output)


if __name__=='__main__':
    main()
