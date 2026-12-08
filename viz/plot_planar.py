"""Render three plots from the planar emitter CLI."""

import argparse
import csv
import math
from pathlib import Path
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--output", type=Path, default=Path("build/planar-emission.png"))
    args = parser.parse_args()

    work_function_ev = 4.5
    fields_gv_m = [1.0 + index / 20 for index in range(81)]
    fields_v_m = [field * 1.0e9 for field in fields_gv_m]
    log10_current = []
    for field in fields_v_m:
        result = subprocess.run(
            [str(args.executable.resolve()), str(field), str(work_function_ev)],
            check=True,
            capture_output=True,
            text=True,
        )
        row, = csv.DictReader(result.stdout.splitlines())
        log10_current.append(float(row["log10_current_density_a_m2"]))

    figure, (barrier, current, fn_plot) = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    reference_field = 3.0
    turning_point_nm = work_function_ev / reference_field
    barrier.plot([0, turning_point_nm], [work_function_ev, 0])
    barrier.fill_between([0, turning_point_nm], [work_function_ev, 0], alpha=0.15)
    barrier.set(title="Triangular barrier at 3 GV/m", xlabel="Distance into vacuum (nm)", ylabel="Barrier energy (eV)")

    current.semilogy(fields_gv_m, [10**value for value in log10_current])
    current.set(title="Emission current density", xlabel="Field F (GV/m)", ylabel="J (A/m²)")

    fn_ordinate = [
        value * math.log(10) - 2 * math.log(field)
        for value, field in zip(log10_current, fields_v_m)
    ]
    fn_plot.plot([1 / field for field in fields_gv_m], fn_ordinate)
    fn_plot.set(title="Fowler–Nordheim plot", xlabel="1/F (m/GV)", ylabel="ln(J/F²) using SI values")

    figure.suptitle("Planar metal emitter · work function 4.5 eV")
    for axes in (barrier, current, fn_plot):
        axes.grid(alpha=0.25)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output, dpi=160)


if __name__ == "__main__":
    main()
