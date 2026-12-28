"""Generate EV-02 panels, call the Fortran emission laws and compare to EV-01."""
import argparse
import csv
from pathlib import Path
import subprocess
import tempfile

import ev01

import numpy as np
from ev02_field import field

GAPS = (5, 10, 15, 20, 25, 30, 50, 80)
MESHES = (64, 128)


def measurements(path):
    groups = {g: [] for g in GAPS}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            if row["series"] == "author_MG":
                continue
            if row["series"] != "measured":
                raise ValueError("Unexpected series")
            current = float(row["current_na"]) if row["current_na"] else np.nan
            if row["current_na"] and not np.isfinite(current):
                raise ValueError("Nonfinite current")
            groups[int(row["gap_nm"])].append((float(row["voltage_v"]), current))
    for g, points in groups.items():
        if len(points) != 101:
            raise ValueError(f"Incomplete gap {g}")
        v, i = np.array(points).T
        if v[0] != 0 or not np.isfinite(v).all() or not (np.diff(v)>0).all():
            raise ValueError("Invalid voltage grid")
        groups[g] = (v, i)
    if sum(np.isfinite(i).sum() for _, i in groups.values()) != 771:
        raise ValueError("Expected 771 measured currents")
    return groups


def predict(groups, out):
    panels, results = out/"panels.txt", out/"predictions.txt"
    peaks = {}
    with panels.open("w") as stream:
        for gap, (v, _) in groups.items():
            for n in MESHES:
                normal, area = field(gap, n)
                peaks[gap, n] = normal.max()
                print(gap, len(area), len(v), file=stream)
                np.savetxt(stream, np.column_stack((normal, area)))
                np.savetxt(stream, v)
    subprocess.run(["fpm", "run", "--profile", "release", "--example", "ev02",
                    "--", str(panels.resolve()), str(results.resolve())], check=True)
    data = np.loadtxt(results)
    predictions = {}
    for gap, (v, _) in groups.items():
        for n in MESHES:
            block = data[(data[:, 0]==gap) & (data[:, 1]==3*n)]
            if not np.array_equal(block[:, 2], v):
                raise ValueError("Voltage alignment failure")
            predictions[gap, n] = block[:, 3:5].T
    return predictions, peaks


def metrics(measured, model, floor):
    use = np.isfinite(measured) & (measured >= floor)
    obs, pred = measured[use], model[use]
    if not len(obs) or not np.all(np.isfinite(pred) & (pred>0)):
        raise ValueError("Missing or invalid prediction in scoring window")
    delta = pred-obs
    return [len(obs), np.mean(abs(delta)), np.sqrt(np.mean(delta**2)),
            100*np.mean(abs(delta)/obs), np.sqrt(np.mean(np.log10(pred/obs)**2))]


def compare(groups, predictions, peaks, out):
    with (out/"summary.csv").open("w", newline="") as s, (out/"comparison.csv").open("w", newline="") as c:
        summary, rows = (csv.writer(f, lineterminator="\n") for f in (s,c))
        summary.writerow("gap_nm,law,floor_na,count,mae_na,rmse_na,mape_pct,rms_decades,median_ratio,mesh_max_pct,peak_per_nm".split(","))
        rows.writerow("gap_nm,voltage_v,measured_na,fn_na,mg_na,fn_delta_na,mg_delta_na,fn_ape_pct,mg_ape_pct".split(","))
        for g, (v, obs) in groups.items():
            fine, coarse = predictions[g,128], predictions[g,64]
            if not np.isfinite(fine).all() or not np.isfinite(coarse).all():
                raise ValueError(f"Outside common model domain at gap {g}")
            for voltage, measured, pair in zip(v, obs, fine.T):
                valid = np.isfinite(measured)
                rows.writerow([g, voltage, measured if valid else "", *pair,
                               *(pair-measured if valid else ["",""]),
                               *(100*abs(pair-measured)/measured if measured>=2 else ["",""])])
            for law, pred, prev in zip(("FN","MG"), fine, coarse):
                for floor in (2, 10, 50):
                    scored = metrics(obs, pred, floor)
                    use = obs>=floor
                    change = 100*np.max(abs(prev[use]/pred[use]-1))
                    summary.writerow([g,law,floor,scored[0],*[f"{a:.8g}" for a in
                                      (*scored[1:],np.median(pred[use]/obs[use]),change,peaks[g,128])]])


def plot(groups, predictions, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator
    colors = ("#bd5019", "#007570")
    labels = ("FN", "MG")
    fig, axes = plt.subplots(4, 2, figsize=(11, 12), layout="constrained")
    fig.suptitle("EV-02    /    Tungsten, R = 4 nm    ·    Uncorrected predictions", weight="bold", fontsize=16)
    ratios, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    for idx, (gap, (v, obs)) in enumerate(groups.items()):
        panel = axes.flat[idx]
        panel.set_yscale("symlog", linthresh=1)
        panel.set(ylim=(-.5, 2e6), xlim=(0, v[-1]), title=f"Gap {gap} nm")
        panel.yaxis.set_major_locator(FixedLocator([0, 1, 100, 1e4, 1e6]))
        panel.set_yticklabels(["0", "1", "100", "10⁴", "10⁶"])
        panel.grid(alpha=.2)
        for k, pred in enumerate(predictions[gap, 128]):
            panel.plot(v, pred, color=colors[k], label=labels[k], lw=2)
            use = obs >= 2
            q = pred[use]/obs[use]
            pos = idx + (k-.5)*.24
            ax.vlines(pos, min(q), max(q), color=colors[k], lw=2)
            ax.scatter(pos, np.median(q), color=colors[k], s=52, label=labels[k] if idx==0 else None)
        panel.scatter(v, obs, s=9, color="#1e2c47", label="Li et al.", zorder=3)
        if idx == 0:
            panel.legend(loc="upper left", frameon=False, ncol=3, fontsize=9)
    fig.supxlabel("Applied voltage (V)")
    fig.supylabel("Current (nA)    ·    linear within ±1 nA, logarithmic above")
    fig.savefig(out/"iv.png", dpi=155)
    ax.set_yscale("log")
    ax.axhline(1, color="#41536a", ls=":", label="Agreement")
    ax.set(ylim=(.6, 1.5e5), xlabel="Gap (nm)", ylabel="Predicted / measured current")
    ax.set_xticks(range(len(GAPS)), list(GAPS))
    ax.set_title("Measured current ≥ 2 nA    /    Median and full range by gap", weight="bold")
    ax.grid(axis="y", alpha=.22)
    ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(.5,.1), frameon=False)
    ratios.savefig(out/"errors.png", dpi=165)
    plt.close("all")


def prepare(path=None):
    """Resolve the default input while respecting explicitly supplied external files."""
    dest = ev01.DATA/"points.csv"
    old = ev01.LEGACY/"points.csv"
    if path is not None and path.resolve() not in (dest.resolve(), old.resolve()):
        return measurements(path)
    if dest.is_file():
        try:
            return measurements(dest)
        except (ValueError, KeyError, TypeError):
            print("EV-02: invalid cached measurements, refreshing EV-01", flush=True)
            ev01.import_points()
            return measurements(dest)
    if old.is_file():
        try:
            groups = measurements(old)
        except (ValueError, KeyError, TypeError):
            print("EV-02: incomplete legacy CSV, rebuilding via EV-01")
        else:
            ev01.DATA.mkdir(parents=True, exist_ok=True)
            if (ev01.LEGACY/"li.rar").is_file() and not (ev01.DATA/"li.rar").exists():
                ev01.cache_source()
            with tempfile.TemporaryDirectory(dir=ev01.DATA) as tmp:
                staged = Path(tmp)/dest.name
                staged.write_bytes(old.read_bytes())
                staged.replace(dest)
            return groups
    print("EV-02: importing EV-01 measurements", flush=True)
    ev01.import_points()
    return measurements(dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("points", type=Path, nargs="?", help="Custom CSV (default: data/ev01/points.csv)")
    parser.add_argument("--output", type=Path, default=Path("build/ev02"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    try:
        groups = prepare(args.points)
    except (OSError, ValueError, ImportError, KeyError, TypeError) as exc:
        parser.error(f"EV-01 input failed: {exc}. See experiments/ev01/README.md")
    predictions, peaks = predict(groups, args.output)
    compare(groups, predictions, peaks, args.output)
    plot(groups, predictions, args.output)


if __name__ == "__main__":
    main()
