"""Visualize independent observables at a matched-current root and tip screen."""
from pathlib import Path
import argparse
import csv

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read(out,name):
    with (out/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def planar(out):
    stats=read(out,'planar-diagnostics')
    data=read(out,'planar-profiles')
    r=next(r for r in stats if r['material']=='W' and float(r['gap_nm'])==30000.)
    v=float(r['voltage_v'])
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout='constrained')
    styles={'lf':('Laplace + FN','tab:blue','--'),'lm':('Laplace + MG','tab:orange',':'),
            'pf':('Poisson + FN','tab:green','-'),'pm':('Poisson + MG','tab:red','-')}
    for m,(label,color,ls) in styles.items():
        rows=[x for x in data if x['material']=='W' and float(x['gap_nm'])==30000. and x['model']==m]
        x=np.array([float(t['x_over_d']) for t in rows])
        u=np.array([float(t['potential_over_v']) for t in rows])
        f=np.array([float(t['field_v_nm']) for t in rows])
        # Both Laplace solutions have identical empty-gap fields.
        if m!='lm':
            ax[0,0].plot(x,(x-u)*v/1e3,label=label,color=color,ls=ls)
            ax[0,1].plot(x,f,label=label,color=color,ls=ls)
        if m[0]=='p':
            rho=np.array([abs(float(t['charge_density_c_m3'])) if t['charge_density_c_m3'] else np.nan for t in rows])
            ax[1,0].plot(x[1:],rho[1:],label=label,color=color,ls=ls)
        if m!='lm':
            ax[1,1].plot(x,[float(t['integrated_charge_magnitude_c_m2']) for t in rows],
                         label=label,color=color,ls=ls)
    ax[0,0].set(ylabel='Potential depression (kV)',title='Relative to empty gap')
    ax[0,1].set(ylabel='Extracting field (V/nm)',title='Electric field')
    ax[1,0].set(xscale='log',yscale='log',ylabel='Charge magnitude (C/m³)',title='Poisson source density')
    ax[1,1].set(ylabel='Integrated charge magnitude (C/m²)',title='Gauss charge from cathode')
    for a in ax.flat:
        a.set(xlabel='Normalized position x/d')
        a.grid(alpha=.22);a.legend(fontsize=8)
    fig.suptitle(f'MV-07D · W, 30 µm, {v/1000:.3f} kV · matched current, different fields')
    fig.savefig(out/'planar-profiles.png',dpi=150)
    plt.close(fig)
    # Sensitivity of the closest root for all 15 archived cases.
    data=read(out,'planar-perturbations')
    types=['gap_minus','gap_plus','phi_minus','phi_plus']
    fig,ax=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    for name,color in zip(types,('tab:blue','tab:orange','tab:green','tab:purple')):
        rr=[r for r in data if r['perturbation']==name]
        label={'gap_minus':'gap −1%','gap_plus':'gap +1%','phi_minus':'φ −0.05 eV','phi_plus':'φ +0.05 eV'}[name]
        a=[r for r in rr if r['fixed_bias_status']=='resolved']
        b=[r for r in rr if r['root_status']=='root']
        ax[0].scatter([float(r['voltage_v'])/1000 for r in a],
                      [100*float(r['signed_current_error']) for r in a],label=label,color=color)
        ax[1].scatter([float(r['voltage_v'])/1000 for r in b],
                      [100*float(r['root_relative_shift']) for r in b],label=label,color=color)
    for a in ax:
        a.axhline(0,color='gray',ls=':',lw=.8)
        a.set(xlabel='Original matching voltage (kV)');a.grid(alpha=.2)
    ax[0].set(ylabel='Current mismatch at original bias (%)',title='Fixed-bias sensitivity')
    ax[1].set(ylabel='Shift of nearest matching voltage (%)',title='Re-solved coincidence')
    ax[0].legend(fontsize=8)
    fig.suptitle('MV-07C · 15 ideal planar roots · outside-domain points omitted')
    fig.savefig(out/'planar-sensitivity.png',dpi=150)
    plt.close(fig)


def tip(out):
    data=read(out,'tip-cancellation')
    fig,ax=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    for a,gap in zip(ax,(5,80)):
        for mesh,marker,color in [(32,'o','tab:blue'),(64,'s','tab:orange')]:
            rows=sorted([r for r in data if float(r['gap_nm'])==gap and float(r['mesh'])==mesh],
                        key=lambda r:float(r['nominal_first_ring_v_nm']))
            # NaN separates unresolved points and prevents drawing fictitious bridges.
            y=[100*float(r['lf_na'])/float(r['pm_na']) if r['status']=='resolved' else np.nan for r in rows]
            a.plot([float(r['nominal_first_ring_v_nm']) for r in rows],y,marker=marker,
                   color=color,label=f'N={mesh}')
            for r in rows:
                if r['status']!='resolved':
                    a.axvline(float(r['nominal_first_ring_v_nm']),color=color,ls=':',alpha=.5)
        a.axhspan(80,120,color='tab:green',alpha=.12,label='±20% match band')
        a.axhline(100,color='gray',ls='--',lw=1)
        a.set(yscale='log',xlabel='Base-grid nominal first-ring field (V/nm)',ylabel='LF / PM (%)',
              title=f'{gap} nm gap',ylim=(.25,140))
        a.grid(alpha=.2);a.legend(fontsize=8)
    fig.suptitle('MV-07D · rounded 4 nm tip · same vacuum bias, no circuit drop')
    fig.savefig(out/'tip-cancellation.png',dpi=150)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--planar-only',action='store_true')
    a=p.parse_args()
    planar(a.output)
    if not a.planar_only: tip(a.output)


if __name__=='__main__':main()
