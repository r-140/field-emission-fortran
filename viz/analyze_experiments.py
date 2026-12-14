"""Plot the cap sweep and compare the reported tungsten slopes."""

import argparse
import csv
from itertools import groupby
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sweep", type=Path)
    parser.add_argument("--slopes", type=Path, default=Path("experiments/tungsten-madanat/data/slopes.csv"))
    parser.add_argument("--output", type=Path, default=Path("build/experiments"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    sweep = sorted(read_rows(args.sweep), key=lambda row: (row["metal"], float(row["apex_field_v_m"])))
    figure, (current_plot, slope_plot, residual_plot) = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    for metal, points in groupby(sweep, key=lambda row: row["metal"]):
        points = list(points)
        fields = [float(point["apex_field_v_m"]) / 1e9 for point in points]
        currents = [float(point["current_a"]) for point in points]
        current_plot.semilogy(fields, currents, label=metal)

    slopes = read_rows(args.slopes)
    reference = next(row for row in slopes if row["sample"] == "W1")
    slope_per_nm = float(reference["reported_slope_magnitude"]) / float(reference["sem_radius_nm"])
    comparison = []
    for row in slopes:
        observed = float(row["reported_slope_magnitude"])
        predicted = slope_per_nm * float(row["sem_radius_nm"])
        comparison.append({
            **row,
            "role": "calibration" if row["sample"] == "W1" else "held_out",
            "predicted_slope_magnitude": f"{predicted:.6f}",
            "relative_error_pct": f"{100 * (predicted / observed - 1):.6f}",
        })
    with (args.output / "slope-comparison.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(comparison[0]))
        writer.writeheader()
        writer.writerows(comparison)

    labels = [row["sample"] + (" (fit)" if row["role"] == "calibration" else "") for row in comparison]
    slope_plot.plot(labels, [float(row["reported_slope_magnitude"]) for row in comparison], "o-", label="Published")
    slope_plot.plot(labels, [float(row["predicted_slope_magnitude"]) for row in comparison], "s--", label="Radius scaling")
    residual_plot.bar(labels, [float(row["relative_error_pct"]) for row in comparison])
    current_plot.set(title="Calculated cap current", xlabel="Apex field (GV/m)", ylabel="Current (A)")
    slope_plot.set(title="Tungsten FN slope magnitudes", ylabel="Slope in the paper’s convention")
    residual_plot.set(title="Slope deviation", ylabel="Relative deviation (%)")
    current_plot.legend()
    slope_plot.legend()
    for axes in (current_plot, slope_plot, residual_plot):
        axes.grid(axis="y", alpha=0.25)
    figure.savefig(args.output / "experiment-comparison.png", dpi=160)


if __name__ == "__main__":
    main()
