"""Visualize EV-07H normalized transition errors without hiding failed studies."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    path=parser.parse_args().directory
    with (path/'studies.csv').open() as f:studies=list(csv.DictReader(f))
    with (path/'transitions.csv').open() as f:edges=list(csv.DictReader(f))
    # For source-model sensitivities both intervals matter. For numerical
    # refinement display the final transition (and report status separately).
    metrics=['current','charge','optics']
    labels=[f"{r['gap_nm']} nm / {r['case']} / {r['law']} / {r['study']}" for r in studies]
    values=np.full((len(studies),3),np.nan)
    for i,r in enumerate(studies):
        es=[e for e in edges if all(e[k]==r[k] for k in ('gap_nm','case','law','study'))]
        if r['resolved']!=r['expected'] or len(es)!=2:continue
        for j,k in enumerate(metrics):
            values[i,j]=max(float(e[k+'_score']) for e in es) if r['kind']=='source_sensitivity' else float(es[-1][k+'_score'])
    # Color represents factor of tolerance. Values under 0.01 share a color,
    # but their actual values are still annotated. Missing data stay gray.
    cmap=plt.get_cmap('RdYlGn_r').copy();cmap.set_bad('#dedede')
    top=max(100.,np.nanmax(values) if np.isfinite(values).any() else 100.)
    fig,ax=plt.subplots(figsize=(11,max(4,.42*len(studies)+2.2)),layout='constrained')
    im=ax.imshow(np.ma.masked_invalid(np.maximum(values,.01)),aspect='auto',cmap=cmap,
                 norm=LogNorm(vmin=.01,vmax=top))
    ax.set_xticks(range(3),['Current','Charge / suppression','Optics'])
    ax.set_yticks(range(len(labels)),labels,fontsize=8)
    for i,r in enumerate(studies):
        for j,k in enumerate(metrics):
            v=values[i,j];status=r[k+'_status']
            label='—' if not np.isfinite(v) else f'{v:.3g}×\n{status.upper()}'
            ax.text(j,i,label,ha='center',va='center',fontsize=8,
                    color='white' if np.isfinite(v) and (v>30 or v<.018) else '#202020')
    fig.colorbar(im,ax=ax,label='Normalized error / chosen tolerance (1 = threshold)')
    ax.set_title('EV-07H · independent convergence and sensitivity\nNumerical: last interval; source sensitivity: worst interval')
    fig.savefig(path/'convergence.png',dpi=150)
    plt.close(fig)
if __name__=='__main__':main()
