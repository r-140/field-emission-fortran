"""Check the MV-04 current budget and render the figures for the report."""
import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

NAMES = {"disk": "Disk", "sphere": "Hemisphere", "cone": "Cone",
         "gate": "Gated tip", "array": "Array cell"}
COLORS = ["#6b7382", "#b65b14", "#097c78", "#6144a0", "#1662ad"]


def read(path):
    with path.open() as stream:
        for line in stream:
            if line.startswith("geometry,cells,"):
                break
        else:
            raise ValueError("Missing MV-04 CSV header")
        rows = list(csv.DictReader(stream, fieldnames=line.strip().split(",")))
    for row in rows:
        for key in row.keys() - {"geometry", "band"}:
            row[key] = float(row[key])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--output", type=Path, default=Path("build/mv04"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data = read(args.csv)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    profile, (c, d) = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    fig.suptitle("MV-04    /    Emitted current per tungsten site", weight="bold", fontsize=16)
    profile.suptitle("MV-04    /    Surface profiles at 5 V/nm peak field", weight="bold", fontsize=16)
    summary = []
    for i, (name, label) in enumerate(NAMES.items()):
        cell = 0 if i < 2 else 48
        rows = [r for r in data if r["geometry"] == name and r["cells"] == cell and r["n"] == 512]
        totals = sorted((r for r in rows if r["band"] == "total"), key=lambda r: r["target"])
        if [r["target"] for r in totals] != [0, 3, 4, 5]:
            raise ValueError(f"Incomplete sweep for {name}")
        rings = [r for r in rows if r["band"] in ("top", "flank")]
        for t in totals:
            parts = [r for r in rows if r["target"] == t["target"] and r["band"].endswith("_I")]
            for law in ("fn", "mg"):
                current = t[law+"_a"]
                if not math.isclose(sum(p[law+"_a"] for p in parts), current, rel_tol=1e-10):
                    raise ValueError("Band mismatch")
                if t["target"] == 5:
                    check = sum(r[law+"_a_m2"]*r["area_m2"] for r in rings)
                    if not math.isclose(check, current, rel_tol=1e-10):
                        raise ValueError("Surface integral mismatch")
            summary.append([name, t["target"], t["pole_v_nm"], t["scale"], t["fn_a"],
                            t["mg_a"], t["mg_a"]/t["fn_a"], parts[-1]["mg_a"]/t["mg_a"] if i>=2 else 0])
        for offset, law, color in [(-.18, "fn", "#bd561b"), (.18, "mg", "#087975")]:
            a.bar(i+offset, totals[-1][law+"_a"]*1e6, width=.34, color=color,
                  label=law.upper() if i == 0 else None)
        style = dict(label=label, color=COLORS[i], lw=2, ls="--" if i == 4 else "-")
        for t, color in zip(totals[1:], ("#6144a0", "#1662ad", "#097c78")):
            b.scatter(i, t["mg_a"]/t["fn_a"], color=color, s=42,
                      label=f"{t['target']:g} V/nm" if i == 0 else None)
        s = [r["s_nm"] for r in rings]
        c.plot(s, [r["field_v_nm"] for r in rings], **style)
        cumulative = np.cumsum([r["mg_a"] for r in rings])
        d.plot(s, 100*cumulative/cumulative[-1], **style)
    a.set(yscale="log", ylabel="Current (µA, log scale)", title="Peak field 5 V/nm")
    a.set_xticks(range(5), NAMES.values(), rotation=15)
    a.legend(frameon=False)
    b.set(ylabel="Total current ratio MG / FN", title="Gain at matched peak fields")
    b.set_xticks(range(5), NAMES.values(), rotation=15)
    b.legend(frameon=False, loc="center", bbox_to_anchor=(.5,.72), ncol=3, fontsize=9)
    c.set(xlabel="Surface distance from pole or center (nm)", ylabel="Normal field (V/nm)")
    c.legend(frameon=False)
    d.set(xlabel="Surface distance (nm)", ylabel="Cumulative MG current (%)", xlim=(0, 140))
    for ax in (a, b, c, d):
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=.22)
    fig.savefig(args.output / "currents.png", dpi=160)
    profile.savefig(args.output / "profiles.png", dpi=160)
    with (args.output / "summary.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("geometry,target,pole_v_nm,scale,fn_a,mg_a,gain,mg_flank_fraction".split(","))
        writer.writerows(summary)


if __name__ == "__main__":
    main()
