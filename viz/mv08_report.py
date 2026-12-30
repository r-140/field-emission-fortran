"""Visualize sampled validity evidence without extrapolating across gaps."""
import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import numpy as np


def read(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        return list(csv.DictReader(f))


def errors(rows):
    return np.array([100*float(r['signed_error']) for r in rows])


def plot(folder):
    points={r['point_id']:r for r in read(folder/'points.csv.gz')}
    comparisons=read(folder/'comparisons.csv.gz')
    four=read(folder/'four-models.csv.gz')
    mats=('W_Li','W','Mo','Pt')
    colors=dict(zip(mats,['#2166ac','#4393c3','#b2182b','#ef8a62']))
    fig,axes=plt.subplots(2,2,figsize=(11,7.8),sharex=True,layout='constrained')
    for ax,metric,candidate in zip(axes.flat,
        ['current_density','elasticity','current_density','elasticity'],
        ['planar_mg','planar_mg','fn','fn']):
        for m in mats:
            rows=sorted((r for r in comparisons if points[r['point_id']]['campaign']=='local_planar'
                  and points[r['point_id']]['material']==m and r['metric']==metric and r['candidate']==candidate),
                  key=lambda r:float(points[r['point_id']]['field_v_nm']))
            ax.plot([float(points[r['point_id']]['field_v_nm']) for r in rows],errors(rows),
                    color=colors[m],label=m,linewidth=1.6)
        ax.axhspan(-5,5,color='#5aaa71',alpha=.14)
        ax.axhline(0,color='.45',lw=.8)
        ax.set_yscale('symlog',linthresh=5)
        ax.set_title(f'{candidate.replace("_"," ").upper()} vs energy-resolved: '+(
                     'current density' if metric=='current_density' else 'log-field slope'))
        ax.set_ylabel('Signed error (%)')
        ax.grid(alpha=.2)
    for ax in axes[-1]: ax.set_xlabel('Local field (V/nm)')
    axes[0,0].legend(ncol=2,fontsize=9)
    fig.suptitle('Local emission-law validity in the planar SN domain\nGreen band: ±5%; reference is semiclassical, not exact scattering')
    fig.savefig(folder/'local-law-map.png',dpi=155);plt.close(fig)

    # Discrete matching at fixed vacuum voltage. The two transport domains
    # are plotted separately: no interpolation or extrapolation across gaps.
    fig,axes=plt.subplots(2,2,figsize=(11.5,8),layout='constrained')
    for ax,(mode,err,title) in zip(axes.flat,[
        ('classical','error_lm_pm','Laplace + MG vs Poisson + MG'),
        ('classical','error_lf_pm','Laplace + FN vs Poisson + MG'),
        ('relativistic_ideal','error_lm_pm','Laplace + MG vs Poisson + MG'),
        ('relativistic_ideal','error_lf_pm','Laplace + FN vs Poisson + MG')]):
        rows=[r for r in four if r['metric']=='current_density' and
              points[r['point_id']]['campaign']=='planar_grid' and
              points[r['point_id']]['material']=='W' and points[r['point_id']]['transport']==mode]
        xx=[float(points[r['point_id']]['voltage_v']) for r in rows]
        yy=[float(points[r['point_id']]['gap_nm']) for r in rows]
        zz=np.array([100*float(r[err]) for r in rows])
        # Saturation at ±10^4 % keeps small deviations visible.
        sc=ax.scatter(xx,yy,c=zz,s=10,cmap='RdBu_r',
                      norm=SymLogNorm(linthresh=5,vmin=-1e4,vmax=1e4))
        ax.set(xscale='log',yscale='log',xlabel='Vacuum voltage (V)',ylabel='Gap (nm)',
               title=title+'\n'+mode.replace('_',' '))
        passrows=[r for r in rows if abs(float(r[err]))<=.05]
        ax.scatter([float(points[r['point_id']]['voltage_v']) for r in passrows],
                   [float(points[r['point_id']]['gap_nm']) for r in passrows],
                   facecolors='none',edgecolors='#157a45',s=27,linewidth=.7)
        if err=='error_lf_pm':
            canc=[r for r in rows if r['cancellation_5pct']=='True']
            ax.scatter([float(points[r['point_id']]['voltage_v']) for r in canc],
                       [float(points[r['point_id']]['gap_nm']) for r in canc],
                       marker='x',c='black',s=29,linewidth=.9)
        fig.colorbar(sc,ax=ax,label='Signed current error (%)',extend='both')
    fig.suptitle('W (4.55 eV): sampled planar validity at fixed vacuum voltage\nGreen ring = current within 5%; black × = cancellation, not approval')
    fig.savefig(folder/'planar-validity-map.png',dpi=155);plt.close(fig)

    fig,axes=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    for ax,metric,title in zip(axes.flat,['current','first_ring_field','area','spot_rms'],
                              ['Total emitted current','First-ring field','Effective area','Cap-only spot RMS']):
        for gap,c in [('5','#2166ac'),('80','#b2182b')]:
            for path,ls in [('error_lm_pm','-'),('error_lf_pm','--')]:
                rows=sorted([r for r in four if r['metric']==metric and
                        points[r['point_id']]['campaign']=='rounded_tip_four' and
                        points[r['point_id']]['gap_nm']==gap and
                        points[r['point_id']]['mesh']=='32' and r[path]!=''],
                        key=lambda r:float(points[r['point_id']]['voltage_v']))
                # Lines connect actual samples only; no numerical crossing is inferred.
                ax.plot([float(points[r['point_id']]['voltage_v']) for r in rows],
                        [100*float(r[path]) for r in rows],marker='o',ms=4,color=c,ls=ls,
                        label=f'{gap} nm, '+('LM/PM' if path=='error_lm_pm' else 'LF/PM'))
                fine=[r for r in four if r['metric']==metric and
                        points[r['point_id']]['campaign']=='rounded_tip_four' and
                        points[r['point_id']]['gap_nm']==gap and
                        points[r['point_id']]['mesh']=='64' and r[path]!='']
                ax.scatter([float(points[r['point_id']]['voltage_v']) for r in fine],
                           [100*float(r[path]) for r in fine],marker='D',s=42,
                           facecolors='none',edgecolors=c)
        ax.axhspan(-5,5,color='#5aaa71',alpha=.14)
        ax.axhline(0,color='.45',lw=.8);ax.set_title(title);ax.set_xlabel('Vacuum voltage (V)')
        ax.set_ylabel('Signed error (%)');ax.grid(alpha=.2)
    axes[0,0].set_yscale('symlog',linthresh=5)
    axes[0,0].legend(fontsize=8,loc='best',ncol=2)
    fig.suptitle('Rounded W tip: fixed-voltage pilot, not curvature-qualified\nN=32 circles; N=64 open diamonds; absent points remain unresolved')
    fig.savefig(folder/'tip-validity-map.png',dpi=155);plt.close(fig)

    # Device-level comparison against the energy-resolved Poisson control.
    fig,axes=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
    for ax,metric in zip(axes,['current_density','differential_conductance']):
        for candidate,marker in [('poisson_planar_mg','o'),('laplace_fn','x')]:
            rows=[r for r in comparisons if points[r['point_id']]['campaign']=='classical_ER_control'
                  and r['metric']==metric and r['candidate']==candidate and r['reference']=='poisson_energy_resolved']
            ax.scatter([float(points[r['point_id']]['field_v_nm']) for r in rows],errors(rows),
                       alpha=.65,s=22,marker=marker,label=candidate.replace('_',' '))
        ax.axhspan(-5,5,color='#5aaa71',alpha=.14);ax.axhline(0,color='.45',lw=.8)
        ax.set_yscale('symlog',linthresh=5)
        ax.set(xlabel='Nominal field V/d (V/nm)',ylabel='Signed error (%)',
               title=metric.replace('_',' '));ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.suptitle('Classical planar controls vs independently closed Poisson + energy-resolved emission')
    fig.savefig(folder/'energy-resolved-controls.png',dpi=155);plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    plot(p.parse_args().folder)
