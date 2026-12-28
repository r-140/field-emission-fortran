"""Plot MV-03 slope estimates, sensitivity and curvature from the Fortran CSV."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np


def read_grid(path):
    with path.open() as stream:
        for line in stream:
            if line.startswith("metal,phi_ev,grid,"):
                break
        else:
            raise ValueError("Missing MV-03 header")
        rows = np.genfromtxt(stream, names=line.strip().split(","), delimiter=",",
                             dtype=None, encoding="utf8", autostrip=True)
    if rows.size != 17912:
        raise ValueError("Expected the complete MV-03 sweep")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--output", type=Path, default=Path("build/mv03"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows = read_grid(args.csv)
    local = rows[(rows["half_width"] == .005) & (rows["state"] == "eligible")]
    field = local[local["grid"] == "field"]
    colors = {"W": "#007875", "Mo": "#cb571c", "Pt": "#57449c"}
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    fig.suptitle("MV-03    /    Fowler–Nordheim plots and local slopes", weight="bold", fontsize=17)
    (curve, error), (scale, shift) = axes
    for metal, color in colors.items():
        a = field[field["metal"] == metal]
        style = dict(color=color, lw=2, label=metal, ls="--" if metal == "Mo" else "-")
        error.plot(a["field_v_nm"], a["error_pct"], **style)
        b = local[(local["metal"] == metal) & (local["grid"] == "scaled")]
        # Residuals expose the small separation hidden by the common trend.
        if metal == "W":
            reference = b["error_pct"]
        scale.plot(b["f"], b["error_pct"]-reference, **style)
    w = field[field["metal"] == "W"]
    for key, name, color in [("y_fn", "FN", "#cb571c"), ("y_mg", "MG", "#007875")]:
        curve.plot(1/w["field_v_nm"], w[key], label=name, color=color, lw=2)
    curve.set(title="W   /   Vertical separation and slope", xlabel="1/F (nm/V)",
              ylabel="ln(J/F²) in SI units")
    error.axhline(5, color="#526175", ls=":", label="5% tolerance")
    error.set(title="Local slope error relative to MG", xlabel="Field (V/nm)", ylabel="Error (%)")
    scale.set(title="Residual after matching scaled field", xlabel="Scaled field f",
              ylabel="Error minus W error (percentage points)")
    for width, label in [(.01, "Difference ±1%"), (.05, "Fit ±5%"), (.1, "Fit ±10%")]:
        s = rows[(rows["grid"] == "field") & (rows["metal"] == "W")
                 & (rows["state"] == "eligible") & (rows["half_width"] == width)]
        baseline = np.interp(s["field_v_nm"], w["field_v_nm"], w["error_pct"])
        shift.plot(s["field_v_nm"], s["error_pct"]-baseline, label=label, lw=2)
    shift.set(title="W   /   Sensitivity to reciprocal-field width", xlabel="Field (V/nm)",
              ylabel="Change vs ±0.5% (percentage points)")
    for ax in axes.flat:
        ax.grid(alpha=.22)
        ax.legend(frameon=False)
    fig.savefig(args.output / "slopes.png", dpi=170)
    plt.close(fig)

    sweep = rows[(rows["metal"] == "--") & (rows["half_width"] == .005)]
    sweep = np.sort(sweep, order=["phi_ev", "field_v_nm"]).reshape(41, 100)
    x, y = sweep["field_v_nm"][0], sweep["phi_ev"][:, 0]
    state = sweep["state"]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
    masks = {"below_floor": "#dae4f1", "masked": "#444c5d", "unresolved": "#ff9780"}
    for ax, key, title, unit in zip(axes, ["error_pct", "c_mg"],
                                    ["Local slope error", "MG second derivative"],
                                    ["% relative to MG", "(V/nm)²"]):
        z = np.where(state == "eligible", sweep[key], np.nan)
        mesh = ax.pcolormesh(x, y, z, shading="nearest", cmap="viridis")
        fig.colorbar(mesh, ax=ax, label=unit)
        if key == "error_pct":
            lines = ax.contour(x, y, z, levels=[5, 10], colors="white", linewidths=1.2)
            ax.clabel(lines, fmt="%g%%")
        for status, color in masks.items():
            ax.pcolormesh(x, y, np.where(state == status, 1., np.nan), shading="nearest",
                          cmap=matplotlib.colors.ListedColormap([color]))
        ax.set(title=title, xlabel="Field (V/nm)", ylabel="Work function (eV)")
    fig.legend(handles=[Patch(color=c, label=s.replace("_", " ")) for s, c in masks.items()
                        if (state == s).any()], ncol=3, loc="upper center", frameon=False)
    fig.get_layout_engine().set(rect=(0, 0, 1, .91))
    fig.savefig(args.output / "maps.png", dpi=170)


if __name__ == "__main__":
    main()
