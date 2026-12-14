"""Summarize surface currents and plot the finest mesh."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def summarize(x):
    cap = x["band"] == "cap"
    if not cap.any() or cap.all() or not np.all(np.diff(x["s_m"]) > 0):
        raise ValueError("Expected ordered cap and cone rings")
    s = x["s_m"]*1e9
    # Midpoints are uniform within each band. Quantiles refer to the ring edges.
    ds = np.where(cap, 2*s[0], s[-1]-s[-2])
    edges = np.r_[0, s+ds/2]
    di = x["ring_a"]
    # Preserve the cone current even when it is below one ulp of the total.
    a, b = di[cap].sum(), di[~cap].sum()
    cdf = np.r_[0, np.cumsum(di)/(a+b)]
    s50, s90, s99 = np.interp([.5,.9,.99],cdf,edges)
    area = (a+b)*np.exp(-x["pole_ln_j"][0])*1e18
    return dict(cells=x["cells"][0],cap_a=a,cone_a=b,total_a=a+b,cone_fraction=b/(a+b),
                effective_nm2=area,s50_nm=s50,s90_nm=s90,s99_nm=s99), edges,cdf


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile",type=Path)
    parser.add_argument("--output",type=Path,default=Path("build"))
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    data = np.genfromtxt(args.profile,names=True,dtype=None,encoding="utf8",delimiter=",")
    rows = []
    for cells in np.unique(data["cells"]):
        x = data[data["cells"] == cells]
        row,edges,cdf = summarize(x)
        rows.append(row)
    summary = args.output/"surface-summary.csv"
    with summary.open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(summary.read_text())
    s = x["s_m"]*1e9
    join = edges[np.count_nonzero(x["band"] == "cap")]
    blue, green, orange = "#21578d", "#007667", "#a14b18"
    fig,axes = plt.subplots(2,2,figsize=(11,6.6),layout="constrained")
    fig.suptitle(f"Tungsten tip   /   100 V   /   {cells} cells per apex radius",weight="bold",fontsize=15)
    field, density, rings, cumulative = axes.flat
    for ax in axes.flat:
        ax.spines[["top","right"]].set_visible(False)
        ax.set_xlabel("Arc length from apex (nm)")
        ax.grid(axis="y",alpha=.22)
    field.set_title("Normal field (GV/m)",loc="left",weight="bold")
    field.axvspan(join,edges[-1],color=orange,alpha=.08)
    field.plot(s,x["field_v_m"]/1e9,color=blue)
    field.axvline(join,color=orange,ls="--",lw=1)
    field.text(0.13,.14,"Cap",transform=field.transAxes,color=blue)
    field.text(.63,.78,"Cone",transform=field.transAxes,color=orange)
    field.set_xlim(0,edges[-1])
    density.set_title("Current density near the junction (A/m²)",loc="left",weight="bold")
    density.axvline(join,color=orange,ls="--",lw=1)
    density.semilogy(s,np.exp(np.maximum(x["ln_j"],-150)),color=green)
    density.set(xlim=(0,160),ylim=(1e-49,1e-11))
    density.text(join-4,1e-15,"Junction",ha="right",color=orange)
    rings.set_title("Current per unit arc length (10⁻²⁹ A/nm)",loc="left",weight="bold")
    rings.plot(s,1e29*x["ring_a"]/np.diff(edges),color=blue)
    rings.set_xlim(0,65)
    cumulative.set_title("Cumulative current (%)",loc="left",weight="bold")
    cumulative.plot(edges,100*cdf,color=green)
    cumulative.set(xlim=(0,65),ylim=(0,108))
    for level in (50,90,99):
        pos = row[f"s{level}_nm"]
        cumulative.vlines(pos,0,level,color=orange,ls=":",lw=1.3)
        cumulative.scatter(pos,level,color=orange,s=18)
        cumulative.text(pos+1.1,level-10,f"{level}%  ·  {pos:.1f} nm",fontsize=9)
    fig.savefig(args.output/"surface.png",dpi=160)


if __name__ == "__main__":
    main()
