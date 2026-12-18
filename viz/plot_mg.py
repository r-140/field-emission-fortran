"""Summarize paired FN and cold MG surface profiles."""
import csv
from pathlib import Path
import numpy as np
from plot_surface import summarize, plt

out = Path("build")
data = np.genfromtxt(out/"mg.csv", names=True, dtype=None, encoding="utf8", delimiter=",")
rows = []
fig, axes = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
barrier, density, cumulative = axes
for cells in np.unique(data["cells"]):
    x = data[data["cells"] == cells]
    field = x["pole_field_v_m"][0]
    for law, color in [("FN", "#20588e"), ("MG", "#b54317")]:
        if law == "MG":
            for key in ("ln_j", "ring_a", "pole_ln_j"):
                x[key] = x["mg_"+key]
        row, edges, cdf = summarize(x)
        if law == "FN":
            baseline = row["total_a"]
        rows.append(dict(law=law, pole_v_m=field, pole_j_a_m2=np.exp(x["pole_ln_j"][0]),
                         ratio_to_fn=row["total_a"]/baseline, **row))
        if cells == data["cells"].max():
            density.plot(x["s_m"]*1e9, x["ln_j"]/np.log(10), color=color)
            cumulative.plot(edges, cdf*100, color=color, ls="--" if law == "MG" else "-")
            # Potential energy relative to the Fermi level, z in nm.
            z = np.linspace(.04, 4.2, 2000)
            energy = 4.55 - field*1e-9*z
            if law == "MG":
                energy -= .35999113696/z
            barrier.plot(z, energy, color=color, label=law)
with (out/"mg-summary.csv").open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
print((out/"mg-summary.csv").read_text())
barrier.axhline(0, color="0.4", lw=.8)
barrier.set(xlabel="Distance into vacuum (nm)", ylim=(-1, 5), title="Pole barrier (eV)")
barrier.legend()
density.set(xlabel="Arc length (nm)", xlim=(0, 140), ylim=(-40, -8), title="log₁₀ J  (J in A/m²)")
cumulative.set(xlabel="Arc length (nm)", xlim=(0, 65), title="Cumulative current (%)")
for ax in axes:
    ax.grid(alpha=.2)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle(f"Tungsten   /   100 V   /   {cells} cells per radius   /   0 K", weight="bold")
fig.savefig(out/"mg.png", dpi=160)
fig.savefig(out/"mg.svg")
