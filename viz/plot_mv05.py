"""Render MV-05 and report maximum refinement changes against the finer result."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--output", type=Path, default=Path("build/mv05"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data = {}
    with args.csv.open() as stream:
        for line in stream:
            if line.startswith("geometry,cells,"):
                break
        else:
            raise ValueError("Missing MV-05 header")
        for r in csv.DictReader(stream, fieldnames=line.strip().split(",")):
            key = (r["geometry"], int(r["cells"]), int(r["n"]), int(r["target"]), r["law"])
            values = np.array([float(r[k]) for k in ("current_a", "area_nm2", "s50_nm", "s90_nm", "s99_nm")])
            if key in data or not np.isfinite(values).all() or min(values)<=0 or min(np.diff(values[2:]))<=0:
                raise ValueError(f"Invalid record {key}")
            data[key] = values
    if len(data) != 264:
        raise ValueError("Expected 264 records")
    for title, axis, coarse in [("rings", 2, 512), ("mesh", 1, 32)]:
        changes = []
        for key, values in data.items():
            if key[2] != 1024 or key[1] not in ([48] if axis == 1 else [0, 48]):
                continue
            other = list(key)
            other[axis] = coarse
            changes.append(abs(data[tuple(other)]/values-1)*100)
        print(title, "max change (%) for I, area, s50, s90, s99", np.max(changes, axis=0))
    names = ["disk", "sphere", "cone", "gate", "array"]
    labels = ["Disk", "Hemisphere", "Cone", "Gated tip", "Array cell"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 5), layout="constrained")
    fig.suptitle("MV-05    /    Tungsten at 5 V/nm peak field", weight="bold", fontsize=16)
    for law, color, offset in [("FN", "#b44f14", -.17), ("MG", "#007575", .17)]:
        values = np.array([data[name, 0 if i<2 else 48, 1024, 5, law] for i,name in enumerate(names)])
        y = np.arange(5)+offset
        a.barh(y, values[:, 1], height=.3, color=color, label=law)
        b.hlines(y, values[:, 2], values[:, 4], color=color, lw=2)
        for k, marker in enumerate(["o", "s", "^"]):
            b.scatter(values[:, 2+k], y, color=color, marker=marker, s=35,
                      label=["50%", "90%", "99%"][k] if law=="FN" else None)
    a.set(xlabel="Pole-normalized area (nm²)", title="Effective area   I / J at the pole")
    b.set(xlabel="Distance along surface (nm)", title="Current enclosed from the pole", xlim=(0, 105))
    for ax in (a, b):
        ax.set_yticks(range(5), labels)
        ax.invert_yaxis()
        ax.set_axisbelow(True)
        ax.grid(axis="x", alpha=.22)
        ax.legend(loc="upper center", bbox_to_anchor=(.5, -.14), ncol=3, frameon=False)
    fig.savefig(args.output/"footprint.png", dpi=170)


if __name__ == "__main__":
    main()
