"""Render MV-02 grid results and classify sampled tolerance windows."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np


def load(path):
    groups, floors = {}, set()
    with path.open() as stream:
        for line in stream:
            if line.startswith("metal,phi_ev,"):
                break
        else:
            raise ValueError("Missing MV-02 header")
        for r in csv.DictReader(stream, fieldnames=line.strip().split(",")):
            floors.add(float(r["floor_a_m2"]))
            if float(r["target_pct"]):
                continue
            key = r["metal"], float(r["phi_ev"])
            groups.setdefault(key, []).append((float(r["field_v_nm"]), r["state"],
                                               float(r["error_pct"]), float(r["ln_j_mg"])))
    x = np.arange(1, 101)/10
    if len(floors) != 1 or len(groups) != 44:
        raise ValueError("Expected one floor and 44 complete MV-02 sweeps")
    for rows in groups.values():
        rows.sort()
        if [r[0] for r in rows] != x.tolist():
            raise ValueError("Incomplete or repeated field grid")
    return x, groups, floors.pop()


def classify(rows, limit):
    if any(r[1] == "unresolved" for r in rows):
        return "unresolved"
    valid = [r for r in rows if r[1] == "eligible"]
    if not valid:
        return "below_floor" if any(r[1] == "below_floor" for r in rows) else "masked"
    return "pass_sample" if min(r[2] for r in valid) <= limit else "no_pass"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--output", type=Path, default=Path("build/mv02"))
    args = parser.parse_args()
    x, groups, floor = load(args.csv)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    limits = (1, 5, 10, 50)
    with (out / "summary.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["metal", "phi_ev", "floor_a_m2", "eligible", "min_pct",
                         *[f"at_{t}_pct" for t in limits]])
        for key, rows in groups.items():
            errors = [r[2] for r in rows if r[1] == "eligible"]
            writer.writerow([*key, floor, len(errors), min(errors, default=""),
                             *[classify(rows, t) for t in limits]])

    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    fig.suptitle("MV-02    /    Local emission at fixed work function", weight="bold", fontsize=16)
    colors = iter(["#007d79", "#bf5117", "#53499a"])
    for (symbol, phi), rows in groups.items():
        if symbol == "--":
            continue
        color = next(colors)
        good = np.array([r[1] == "eligible" for r in rows])
        density = np.array([r[3] for r in rows])/np.log(10)
        error = np.array([r[2] for r in rows])
        for ax, y in [(left, density), (right, error)]:
            ax.plot(x, np.where(good, y, np.nan), color=color, lw=2,
                    label=f"{symbol}   {phi:g} eV", ls="--" if symbol == "Mo" else "-")
        if good.any():
            i = np.flatnonzero(good)[0]
            left.scatter(x[i], density[i], color=color, zorder=4)
        left.plot(x, np.where(good, np.nan, density), color=color, alpha=.5, ls=":")
    left.axhline(np.log10(floor), color="#26364a", lw=1, label=f"Floor   {floor:g} A/m²")
    left.set(ylim=(min(-5, np.log10(floor)-2), max(15, np.log10(floor)+2)),
             ylabel="log₁₀ MG density (J in A/m²)", title="First eligible samples marked by dots")
    right.set(ylabel="Absolute relative error (%)", title="FN error relative to MG above the floor")
    if not any(r[1] == "eligible" for (s, _), rows in groups.items() if s != "--" for r in rows):
        right.text(.5, .5, "No eligible samples", ha="center", transform=right.transAxes)
    for ax in (left, right):
        ax.set(xlabel="Local field (V/nm)", xlim=(0, 10))
        ax.grid(alpha=.2)
        ax.legend(frameon=False)
    fig.savefig(out / "materials.png", dpi=170)
    plt.close(fig)

    phi = sorted(p for s, p in groups if s == "--")
    data = [groups["--", p] for p in phi]
    state = np.array([[r[1] for r in row] for row in data])
    z = np.array([[r[2] for r in row] for row in data])
    z[state != "eligible"] = np.nan
    fig, ax = plt.subplots(figsize=(10, 5.6), layout="constrained")
    ax.set_title(f"MV-02    /    FN error relative to MG    ·    floor {floor:g} A/m²", weight="bold")
    if np.isfinite(z).any():
        mesh = ax.pcolormesh(x, phi, z, shading="nearest", cmap="viridis")
        fig.colorbar(mesh, ax=ax, label="Absolute relative error (%)")
    keys = []
    for name, color in [("below_floor", "#e0e9f4"), ("masked", "#474e5e"), ("unresolved", "#ff947a")]:
        if (state == name).any():
            ax.pcolormesh(x, phi, np.where(state == name, 1., np.nan), shading="nearest",
                          cmap=matplotlib.colors.ListedColormap([color]))
            keys.append(Patch(color=color, label={"masked": "f ≥ 1", "below_floor": "Below floor",
                                                  "unresolved": "Unresolved"}[name]))
    if keys:
        ax.legend(handles=keys, loc="upper center", bbox_to_anchor=(.5, -.14), ncol=3, frameon=False)
    ax.set(xlabel="Local field (V/nm)", ylabel="Work function (eV)")
    fig.savefig(out / "error-map.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
