"""EV-05: contact potential and self-consistent series resistance as decorators."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import brentq, nnls

from ev02 import GAPS, MESHES
from ev03 import LEVELS, crossings, write_csv
from ev05_curve import LAWS, Curve, generate

# Source: Li et al. (2025), discussion of Fig. 3, doi:10.1038/s41467-025-60607-6.
# Uniform material work functions in eV used in that paper's model, not measured
# contact potential on this individual tip. Positive Au-W difference reduces
# extracting vacuum voltage with positive measured anode bias.
WORK_W_EV=4.5
WORK_AU_EV=5.1
CONTACT=WORK_AU_EV-WORK_W_EV
# Bulk pure tungsten near 293 K, representative 5.5e-8 ohm m:
# NIST J. Res. 75A (1971), table 5, https://doi.org/10.6028/jres.075A.027
# This is not a measured nano-tip resistivity.
RHO_W=5.5e-8
# Same modeled EV-02 spherical cap and conical frustum; all lengths in nm.
RADIUS=4.
HEIGHT=1600.
THETA=3*np.pi/4
FLANK_SLOPE=.22
TRAIN_GAPS=(5,20,50)
TRAIN_LEVELS=(2,10)


def shank_resistance(rho=RHO_W,radius=RADIUS,height=HEIGHT,theta=THETA,slope=FLANK_SLOPE):
    length=(height-radius*(1-np.cos(theta)))*1e-9
    neck=radius*np.sin(theta)*1e-9
    base=neck+slope*length
    # Integrate rho dz/(pi r(z)^2) over the conical shank. Exclude cap
    # spreading resistance, external contacts and instrument: not a total R.
    return rho*length/(np.pi*neck*base)


R_SHANK=shank_resistance()


def terminal(v,delta,resistance,current_na):
    return v+delta+resistance*current_na*1e-9


def operating(curve,applied,delta,resistance):
    """Solve Vvac + delta + R*I(Vvac) = Vapp; return status, Vvac, I in nA."""
    if not np.all(np.isfinite([applied,delta,resistance])) or resistance<0:
        return 2,np.nan,np.nan
    a,b=curve.voltage[[0,-1]]
    def residual(v):
        return terminal(v,delta,resistance,curve(v))-applied
    fa,fb=residual(a),residual(b)
    tol=32*np.finfo(float).eps*max(abs(applied),np.finfo(float).tiny)
    if fa>tol or fb< -tol:
        return 1,np.nan,np.nan
    if abs(fa)<=tol:
        v=a
    elif abs(fb)<=tol:
        v=b
    else:
        v=brentq(residual,a,b,xtol=1e-11)
    return 0,v,curve(v)


def split(gap,target):
    if gap in TRAIN_GAPS and target in TRAIN_LEVELS:
        return 'train'
    if gap not in TRAIN_GAPS and target not in TRAIN_LEVELS:
        return 'holdout_gap_and_current'
    if gap not in TRAIN_GAPS:
        return 'holdout_gap'
    return 'holdout_current'


def fit_losses(rows):
    """Nonnegative least squares in crossing-voltage space on the declared subset."""
    train=[r for r in rows if r['split']=='train']
    if len(train)!=len(TRAIN_GAPS)*len(TRAIN_LEVELS):
        raise ValueError('Missing calibration rows')
    y=np.array([r['measured_v']-r['vacuum_v'] for r in train])
    i=np.array([r['target_na'] for r in train])
    # V/nA is a numerically conditioned resistance parameter; convert to ohms.
    r=max(0.,np.dot(i,y-CONTACT)/np.dot(i,i))*1e9
    coef=nnls(np.column_stack((np.ones_like(i),i)),y)[0]
    return (CONTACT,r),(coef[0],coef[1]*1e9)


def scenarios(fits):
    return {
        'baseline':(0.,0.),
        'contact_only':(CONTACT,0.),
        'shank_only':(0.,R_SHANK),
        'contact_shank':(CONTACT,R_SHANK),
        # Deliberately hypothetical additional resistance values, not measurements.
        'stress_1Mohm':(CONTACT,1e6),
        'stress_100Mohm':(CONTACT,1e8),
        'stress_1Gohm':(CONTACT,1e9),
        'fit_r':fits[0],
        'fit_delta_r':fits[1],
    }


class CircuitBatch:
    """Compare the Fortran circuit solver with independent scipy root finding."""
    def __init__(self,out,engine):
        self.engine=engine; self.expected=[]
        self.input=out/'circuit-input.txt'; self.output=out/'circuit-results.txt'
        self.stream=self.input.open('w') if engine=='fortran' else None

    def add(self,curve,mode,target,delta=0.,resistance=0.):
        if mode==1:
            v=curve.inverse(target)
            status,i=0,curve(v)
            batch_target=target*1e-9  # A for inverse mode
        else:
            status,v,i=operating(curve,target,delta,resistance)
            batch_target=target # V for operating point
        key=len(self.expected)
        self.expected.append((key,status,v,i*1e-9))
        if self.stream is not None:
            print(key,mode,len(curve.p.x),batch_target,delta,resistance,file=self.stream)
            np.savetxt(self.stream,curve.p.x[None])
            np.savetxt(self.stream,curve.p.c.T)
        return status,v,i

    def finish(self):
        if self.stream is None:
            return
        self.stream.close()
        subprocess.run(['fpm','run','--profile','release','--example','ev05','--',
                        str(self.input.resolve()),str(self.output.resolve())],check=True)
        a=np.loadtxt(self.output,ndmin=2);b=np.array(self.expected)
        if a.shape!=b.shape or not np.array_equal(a[:,:2],b[:,:2]):
            raise ValueError('Circuit batch identity or domain status mismatch')
        valid=a[:,1]==0
        np.testing.assert_allclose(a[valid,2],b[valid,2],rtol=1e-9,atol=1e-9)
        np.testing.assert_allclose(a[valid,3],b[valid,3],rtol=1e-8,atol=1e-18)


def load_curves(path):
    groups={}
    with path.open() as f:
        for r in csv.DictReader(f):
            key=int(r['gap_nm']),int(r['mesh'])
            groups.setdefault(key,[]).append(r)
    result={}
    for (gap,mesh),rows in groups.items():
        rows=sorted(rows,key=lambda a:float(a['voltage_v']))
        v=np.array([float(r['voltage_v']) for r in rows])
        for law in LAWS:
            result[gap,mesh,law]=Curve(v,np.array([float(r[f'{law}_na']) for r in rows]))
    expected={(gap,mesh,law) for gap in GAPS for mesh in MESHES for law in LAWS}
    if set(result)!=expected:
        raise ValueError('Missing or unexpected curve coverage')
    return result


def compare(curves,engine,batch):
    groups=crossings(Path('experiments/ev01/summary.csv'))
    inv=[];ops=[];fit_rows=[]
    for mesh in MESHES:
        for law in LAWS:
            rows=[]
            for gap,vs in groups.items():
                curve=curves[gap,mesh,law]
                for measured,target in zip(vs,LEVELS):
                    _,v,i=batch.add(curve,1,target)
                    required=measured-v
                    row=dict(engine=engine,gap_nm=gap,mesh=mesh,law=law,target_na=target,split=split(gap,target),
                             measured_v=measured,vacuum_v=v,required_offset_v=required,
                             required_r_ohm=(required-CONTACT)/(target*1e-9))
                    rows.append(row)
            inv.extend(rows)
            fits=fit_losses(rows)
            for scenario,(delta,r) in scenarios(fits).items():
                fit_rows.append(dict(engine=engine,mesh=mesh,law=law,scenario=scenario,delta_v=delta,resistance_ohm=r,
                                     calibrated=scenario.startswith('fit'),train_count=6 if scenario.startswith('fit') else 0))
                for row in rows:
                    curve=curves[row['gap_nm'],mesh,law]
                    # Two independent comparisons: required terminal bias at known
                    # target I, and predicted I at the actual measured terminal bias.
                    predicted_v=terminal(row['vacuum_v'],delta,r,row['target_na'])
                    status,v,i=batch.add(curve,0,row['measured_v'],delta,r)
                    # A root beyond a resolved interval is not a zero current.
                    # Retain the one-sided bound implied by the endpoint under
                    # the assumed monotone continuation, not a scored prediction.
                    bound_type='none'; bound_na=np.nan
                    if status==1:
                        if terminal(curve.voltage[0],delta,r,curve.current_na[0])>row['measured_v']:
                            bound_type='upper'; bound_na=curve.current_na[0]
                        else:
                            bound_type='lower'; bound_na=curve.current_na[-1]
                    ops.append(dict(**row,scenario=scenario,delta_v=delta,resistance_ohm=r,
                                    predicted_crossing_v=predicted_v,voltage_residual_v=predicted_v-row['measured_v'],
                                    status=('ok' if status==0 else 'outside_curve' if status==1 else 'invalid'),
                                    operating_vacuum_v=v,predicted_na=i,bound_type=bound_type,bound_na=bound_na,
                                    ratio_to_target=i/row['target_na'],
                                    ohmic_drop_v=r*i*1e-9,
                                    circuit_residual_v=terminal(v,delta,r,i)-row['measured_v']))
    return inv,ops,fit_rows


def summarize(ops):
    result=[]
    for mesh in MESHES:
        for law in LAWS:
            for scenario in dict.fromkeys(r['scenario'] for r in ops):
                rows=[r for r in ops if r['mesh']==mesh and r['law']==law and r['scenario']==scenario]
                for scope in ('all','train','holdout','holdout_gap','holdout_current','holdout_gap_and_current'):
                    a=[r for r in rows if scope=='all' or (scope=='holdout' and r['split']!='train') or r['split']==scope]
                    residual=np.array([r['voltage_residual_v'] for r in a])
                    ratios=np.array([r['ratio_to_target'] for r in a if r['status']=='ok'])
                    result.append(dict(engine=a[0]['engine'],mesh=mesh,law=law,scenario=scenario,scope=scope,
                                       points=len(a),valid_operating_points=len(ratios),
                                       rms_voltage_v=np.sqrt(np.mean(residual**2)),
                                       mean_voltage_residual_v=np.mean(residual),
                                       median_ratio=np.median(ratios) if len(ratios) else np.nan,
                                       rms_decades=np.sqrt(np.mean(np.log10(ratios)**2)) if len(ratios) else np.nan))
    return result


def plot(inv,ops,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    colors=dict(zip(LAWS,('tab:blue','tab:orange','tab:green')))
    labels=dict(zip(LAWS,('Planar MG','Curved MG','Energy-resolved')))
    fig,ax=plt.subplots(1,2,figsize=(11,5.5),layout='constrained')
    for law in LAWS:
        rows=[r for r in inv if r['mesh']==128 and r['law']==law and r['target_na']==10]
        ax[0].plot([r['gap_nm'] for r in rows],[r['required_offset_v'] for r in rows],
                   'o-',color=colors[law],label=labels[law])
    ax[0].axhline(CONTACT,color='black',ls='--',label='Au–W contact estimate')
    ax[0].set(xlabel='Gap (nm)',ylabel='Required voltage loss (V)',title='10 nA: offset needed to match measured bias')
    for law in LAWS:
        for i,target in enumerate(LEVELS):
            rows=[r for r in inv if r['mesh']==128 and r['law']==law and r['target_na']==target]
            ax[1].plot([r['gap_nm'] for r in rows],[r['required_r_ohm']/1e9 for r in rows],
                       marker=('o','s','^')[i],ls=('-','--',':')[i],color=colors[law],
                       label=f'{labels[law]}, {target:g} nA')
    ax[1].set(xlabel='Gap (nm)',ylabel='Required series R (GΩ)',title='With contact fixed at 0.6 V',yscale='log')
    for a in ax:
        a.set_xscale('log');a.set_xticks(GAPS,labels=[str(g) for g in GAPS]);a.grid(alpha=.22)
    ax[0].legend(frameon=False,fontsize=8)
    model_handles=[Line2D([0],[0],color=colors[law],label=labels[law]) for law in LAWS]
    current_handles=[Line2D([0],[0],color='gray',marker=m,ls=ls,label=f'{t:g} nA')
                     for t,m,ls in zip(LEVELS,('o','s','^'),('-','--',':'))]
    ax[1].legend(handles=model_handles+current_handles,loc='upper center',
                 bbox_to_anchor=(.5,-.17),ncol=3,frameon=False,fontsize=8)
    fig.savefig(out/'required-loss.png',dpi=150);plt.close(fig)

    fig,ax=plt.subplots(1,2,figsize=(11,5.3),layout='constrained')
    for law in LAWS:
        for scenario,ls in (('baseline','--'),('contact_shank','-')):
            rows=[r for r in ops if r['mesh']==128 and r['law']==law and r['scenario']==scenario and r['target_na']==10]
            ax[0].plot([r['gap_nm'] for r in rows],[r['ratio_to_target'] for r in rows],
                       marker='o',ls=ls,color=colors[law],label=f'{labels[law]}, {scenario.replace("_"," ")}')
    ax[0].axhline(1,color='gray',ls=':')
    ax[0].set(title='Unfitted: predicted current / 10 nA',yscale='log',xlabel='Gap (nm)',ylabel='Current ratio')
    rows=[r for r in ops if r['mesh']==128 and r['law']=='energy_resolved' and r['scenario']=='fit_delta_r']
    for i,target in enumerate(LEVELS):
        a=[r for r in rows if r['target_na']==target]
        ax[1].plot([r['gap_nm'] for r in a],[r['predicted_crossing_v'] for r in a],'--',color=f'C{i}')
        ax[1].plot([r['gap_nm'] for r in a],[r['measured_v'] for r in a],'-',color=f'C{i}',label=f'{target:g} nA')
        for r in a:
            ax[1].scatter(r['gap_nm'],r['predicted_crossing_v'],facecolors=f'C{i}' if r['split']=='train' else 'none',
                          edgecolors=f'C{i}',marker='o',zorder=4)
    ax[1].set(title='Energy-resolved: fitted offset + R',ylabel='Crossing voltage (V)',xlabel='Gap (nm)')
    ax[1].text(.03,.97,'Solid: measured; dashed: prediction\nFilled: calibration; open: withheld',
               transform=ax[1].transAxes,va='top',fontsize=8)
    for a in ax:
        a.set_xscale('log');a.set_xticks(GAPS,labels=[str(g) for g in GAPS]);a.grid(alpha=.22)
    handles=model_handles+[Line2D([0],[0],color='gray',ls='--',label='Baseline'),
                           Line2D([0],[0],color='gray',ls='-',label='Contact + shank')]
    ax[0].legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,-.17),ncol=3,
                 frameon=False,fontsize=8)
    ax[1].legend(frameon=False,fontsize=8,loc='lower right')
    fig.savefig(out/'comparison.png',dpi=150);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('build/ev05'))
    parser.add_argument('--engine',choices=('fortran','reference'),default='fortran')
    parser.add_argument('--curves',type=Path,help='Reuse complete checked direct-curve table')
    args=parser.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=True)
    if args.curves is None:
        generate(out)
    curves=load_curves(args.curves or out/'curves.csv')
    batch=CircuitBatch(out,args.engine)
    inv,ops,fits=compare(curves,args.engine,batch);batch.finish()
    write_csv(out/'crossings.csv',inv);write_csv(out/'operating.csv',ops)
    write_csv(out/'parameters.csv',fits);write_csv(out/'summary.csv',summarize(ops))
    plot(inv,ops,out)


if __name__=='__main__':
    main()
