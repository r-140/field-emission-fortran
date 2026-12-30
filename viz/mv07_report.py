"""Plot the cancellation locus and a matched four-model voltage window."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from mv07_planar import compare


def read(out,name):
    with (out/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def plot(out):
    locus=read(out,'match-locus')
    roots=read(out,'roots')
    widths=read(out,'intervals')
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    for material,color in zip(('W_Li','W','Mo','Pt'),('tab:blue','tab:orange','tab:green','tab:purple')):
        rows=[r for r in locus if r['material']==material and r['status']=='root']
        ax.plot([float(r['scaled_field']) for r in rows],
                [float(r['relativistic_voltage_v'])/1e3 for r in rows],label=material,color=color)
        r=[x for x in roots if x['material']==material and x['mode']=='relativistic_ideal']
        ax.scatter([float(x['scaled_nominal_field']) for x in r],
                   [float(x['voltage_v'])/1e3 for x in r],color=color,s=18,zorder=3)
    ax.axhline(5,ls='--',color='gray',label='MV-06 classical study ceiling')
    ax.axhline(1000,ls=':',color='gray',label='ideal extension ceiling')
    ax.set(xlabel=r'Nominal scaled field $4QF_L/\phi^2$',ylabel='Matching voltage (kV)',
           yscale='log',ylim=(3,1300),title='MV-07A · ideal relativistic planar coincidence locus')
    ax.grid(alpha=.22);ax.legend(fontsize=9,loc='lower left')
    fig.savefig(out/'match-locus.png',dpi=150)
    plt.close(fig)
    # Representative W point and interval. Re-evaluate the exact branches
    # at near-root voltages, rather than interpolating the coarse scan.
    root=next(r for r in roots if r['material']=='W' and float(r['gap_nm'])==30000.)
    v0=float(root['voltage_v']);d=float(root['gap_nm']);phi=float(root['phi_ev'])
    voltages=np.linspace(v0*.94,v0*1.04,161)
    rows=[compare(v/d,d,phi,'relativistic_ideal') for v in voltages]
    fig,ax=plt.subplots(2,1,figsize=(8,7.2),sharex=True,layout='constrained',
                       gridspec_kw={'height_ratios':[1.25,1]})
    for key,label,ls in [('log_lf','Laplace + FN','--'),('log_lm','Laplace + MG','--'),
                         ('log_pf','Poisson + FN','-'),('log_pm','Poisson + MG','-')]:
        ax[0].plot(voltages/1e3,[np.exp(r[key]) for r in rows],ls=ls,label=label)
    ax[0].set(yscale='log',ylabel='Current density (A/m²)',
              title='W · 30 µm ideal diode · same voltage, four models')
    ax[0].legend(fontsize=9);ax[0].grid(alpha=.22)
    for tol,color in [(.05,'#e6b45e'),(.01,'#79b9a2')]:
        r=next(r for r in widths if r['material']=='W' and float(r['gap_nm'])==d and
               r['mode']=='relativistic_ideal' and float(r['tolerance'])==tol and r['status']=='pass_interval')
        ax[1].axhspan(-100*tol,100*tol,color=color,alpha=.19,label=f'±{tol:.0%} tolerance')
        ax[1].axvline(float(r['voltage_lo_v'])/1e3,color=color,ls=':',lw=1)
        ax[1].axvline(float(r['voltage_hi_v'])/1e3,color=color,ls=':',lw=1)
    ax[1].plot(voltages/1e3,[100*np.expm1(r['g']) for r in rows],color='tab:blue',
               label='Laplace FN vs Poisson MG')
    ax[1].set(xlabel='Vacuum voltage (kV)',ylabel='Signed current error (%)')
    for a in ax:
        a.axvline(v0/1e3,color='black',ls=':',lw=1)
        a.grid(alpha=.22)
    ax[1].legend(fontsize=9,loc='upper left')
    fig.savefig(out/'cancellation-window.png',dpi=150)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    plot(a.output)


if __name__=='__main__': main()
