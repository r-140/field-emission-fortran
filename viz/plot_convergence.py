"""Plot the cap study and estimate observed orders on geometric mesh triples."""
import argparse
import csv
from math import isfinite, log
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def richardson(values, triple):
    a, b, c = triple
    if b*b != a*c or not 0 < a < b < c:
        raise ValueError("Expected geometric refinement")
    first = values[b] - values[a]
    last = values[c] - values[b]
    if first*last <= 0 or abs(first) <= abs(last):
        return None
    order = log(first/last)/log(c/b)
    limit = values[c] + last/((c/b)**order - 1)
    return order, limit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--output", type=Path, default=Path("build/convergence.png"))
    args = parser.parse_args()
    with args.csv.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    cells = [int(row["cells"]) for row in rows]
    if cells != sorted(set(cells)) or len(cells) < 3 or cells[0] <= 0:
        parser.error("Expected increasing positive mesh sizes")
    triples = [(a,b,c) for a in cells for b in cells for c in cells if a < b < c and b*b == a*c]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, unit, scale, label in zip(axes, ["v_m","a"], [1e-9,1e28],
                                    ["Pole field (GV/m)", "Cap current (10⁻²⁸ A)"]):
        for method, name, color, marker in [
            ("forward", "Forward difference", "#294e83", "o"),
            ("corrected", "Curvature correction", "#007b66", "s")]:
            key = f"{method}_{unit}"
            y = {n:float(row[key]) for n,row in zip(cells,rows)}
            if not all(isfinite(x) and x > 0 for x in y.values()):
                parser.error(f"Invalid {key}")
            ax.plot(cells, [x*scale for x in y.values()], marker=marker, label=name, color=color)
            for triple in triples:
                result = richardson(y,triple)
                if result is None:
                    print(key, triple, "No monotone contraction")
                    continue
                p, limit = result
                print(key, triple, f"p={p:.4f} limit={limit:.8e} SI")
            for a,b in [(24,32),(48,72),tuple(cells[-2:])]:
                if a in y and b in y:
                    print(key, f"{a} -> {b}: {100*(y[b]/y[a]-1):+.4f}%")
        ax.set_title(label, loc="left", weight="bold")
        ax.set_xlabel("Cells per apex radius")
        ax.set_xticks(cells)
        ax.grid(axis="y", alpha=.22)
        ax.spines[["top","right"]].set_visible(False)
    axes[0].legend(frameon=False, loc="lower right")
    fig.suptitle("Tungsten cap   /   100 V   •   100 nm apex radius", fontsize=15, weight="bold")
    fig.tight_layout(pad=1.5)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(args.output,dpi=160)


if __name__ == "__main__":
    main()
