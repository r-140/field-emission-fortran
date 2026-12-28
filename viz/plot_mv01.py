"""Plot a combined or single MV-01 CSV, allowing fpm output before the header."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

FN, MG, INK = "#be5019", "#007779", "#172e49"


def read_grid(path):
    groups = {}
    with path.open(encoding="utf-8-sig") as source:
        for line in source:
            if line.startswith("metal,phi_ev,"):
                break
        else:
            raise ValueError("Missing MV-01 CSV header")
        for row in csv.DictReader(source, fieldnames=line.strip().split(",")):
            key = row["metal"].strip(), float(row["phi_ev"])
            field = float(row["field_v_nm"])
            valid = float(row["f"]) < 1
            if row["tunnelling"].strip() != ("T" if valid else "F"):
                raise ValueError(f"Inconsistent mask at {key}, {field}")
            # Convert natural logs directly to decades, even for tiny densities.
            logs = np.array([float(row[k]) for k in ("ln_j_fn", "ln_j_mg")]) / np.log(10)
            points = groups.setdefault(key, {})
            if field in points or (valid and not np.isfinite(logs).all()):
                raise ValueError(f"Duplicate or invalid point at {key}, {field}")
            points[field] = logs if valid else [np.nan, np.nan]
    fields = np.arange(1, 101) / 10
    if not groups or any(sorted(g) != fields.tolist() for g in groups.values()):
        raise ValueError("Expected 100 fields per sweep from 0.1 to 10 V/nm")
    return fields, {k: np.array([g[x] for x in fields]).T for k, g in groups.items()}


def lines(ax, x, fn, mg):
    ax.grid(color="#dde5eb")
    ax.plot(x, fn, "--", color=FN, lw=2, label="FN")
    ax.plot(x, mg, color=MG, lw=2.3, label="MG")


def materials(x, data):
    fig, axes = plt.subplots(2, len(data), figsize=(13, 7), squeeze=False,
                             sharey="row", layout="constrained")
    fig.suptitle("MV-01.1    /    Field emission by material", weight="bold", fontsize=18)
    for (top, bottom), ((symbol, phi), (fn, mg)) in zip(axes.T, data.items()):
        top.set_title(f"{symbol}    ·    φ = {phi:.2f} eV", weight="bold")
        zoom = x >= 2
        lines(top, x[zoom], fn[zoom], mg[zoom])
        top.set_xlim(2, 10)
        top.set_xlabel("Local field (V/nm)")
        top.legend(frameon=False, loc="lower right")
        # The difference in decades is log10(J_MG/J_FN).
        bottom.loglog(x, 10**(mg-fn), color=INK, lw=2.2)
        bottom.grid(which="both", color="#dde5eb", lw=.65)
        bottom.set_xlim(.1, 10)
        bottom.set_xlabel("Local field (V/nm)  ·  log scale")
        i = np.searchsorted(x, 5)
        ratio = 10**(mg[i]-fn[i])
        bottom.scatter(5, ratio, color=MG, zorder=3)
        bottom.annotate(f"{ratio:.1f}× at 5 V/nm", (5, ratio), xytext=(0, -21),
                        textcoords="offset points", ha="right", color=MG, weight="bold")
    axes[0, 0].set_ylabel("log₁₀ J   (J in A/m²)")
    axes[1, 0].set_ylabel("Current density ratio   MG / FN")
    return fig


def work_functions(x, data):
    phi = np.array(sorted(data))
    if not np.array_equal(phi, np.arange(20, 61)/10):
        raise ValueError("Expected 41 work functions from 2 to 6 eV")
    fn, mg = np.stack([data[p] for p in phi], axis=1)
    fig = plt.figure(figsize=(13, 7), layout="constrained")
    fig.suptitle("MV-01.2    /    Sensitivity to work function", weight="bold", fontsize=18)
    grid = fig.add_gridspec(2, 2, width_ratios=[1.6, 1])
    ax = fig.add_subplot(grid[:, 0])
    ax.set_title("MG enhancement over FN  ·  log₁₀ (MG / FN)")
    ax.set_facecolor("#e6ebf0")
    mesh = ax.pcolormesh(x, phi, mg-fn, shading="nearest", cmap="viridis")
    fig.colorbar(mesh, ax=ax, orientation="horizontal", pad=.08, aspect=40,
                 label="Difference in decades   ·   2 = 100×,   3 = 1,000×")
    ax.set(xlabel="Local field (V/nm)", ylabel="Work function φ (eV)")
    ax.text(8, 2.4, "f ≥ 1\nmasked", ha="center", color=INK, weight="bold")
    for j, field in enumerate((3, 7)):
        ax.axvline(field, color="white", ls=":", lw=1.6)
        cut = fig.add_subplot(grid[j, 1])
        i = np.searchsorted(x, field)
        lines(cut, phi, fn[:, i], mg[:, i])
        cut.set(xlim=(2, 6), ylabel="log₁₀ J   (J in A/m²)", xlabel="Work function φ (eV)")
        cut.set_title(f"Local field   {field} V/nm", weight="bold")
        cut.legend(frameon=False)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--output", type=Path, default=Path("build/mv01"))
    args = parser.parse_args()
    x, groups = read_grid(args.csv)
    args.output.mkdir(parents=True, exist_ok=True)
    metals = {k: v for k, v in groups.items() if k[0] != "--"}
    sweep = {p: v for (s, p), v in groups.items() if s == "--"}
    for name, plot, data in [("materials", materials, metals), ("phi", work_functions, sweep)]:
        if data:
            fig = plot(x, data)
            fig.savefig(args.output / f"mv01-{name}.png", dpi=180)
            plt.close(fig)


if __name__ == "__main__":
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK})
    main()
