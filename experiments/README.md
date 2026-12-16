# Field Emission Experiments

Start with the exact field between plates, check the emission law, then add curvature and solve for the field on the metal. The final studies test convergence and locate the emitting region. Use the [report template](TEMPLATE.md) for new experiments.

| Physical question | Experiment | Quantity to inspect |
| --- | --- | --- |
| Does the field scale inversely with separation? | [Parallel plates](parallel-plates.md) | Field in V/m |
| Does the barrier give the expected emission law? | [Planar emitter and WKB](planar-emission.md) | Slope and barrier exponent |
| How much does the work function change the current? | [Material sweep](cap-sweep.md) | Cap current at fixed apex field |
| Can radius alone explain two measured slopes? | [Madanat tungsten tips](tungsten-madanat/README.md) | Prediction error on W2 |
| How sensitive is the apex field to the numerical domain? | [Rounded tip](rounded-tip.md) | Field enhancement and mesh change |
| How much does the assumed field profile matter? | [Laplace versus cosine](cap-laplace/README.md) | Two cap currents at matched pole field |
| Does the derivative converge? | [Cap convergence](cap-convergence/README.md) | Current and observed order |
| Where does emission originate? | [Full surface](surface-profile/README.md) | Cone fraction and s99 |

Run the commands from the repository root. The Fortran examples and checks use GNU Fortran.

Edit [materials](../src/materials.f90) for metal symbols and work functions. Set the two tip geometries, field sweep, anode voltage and mesh parameters in [experiment parameters](../src/experiment_parameters.f90), then recompile. The anode coordinate is measured from the cathode plane. The axial derivative requires two mesh steps above the apex. The cap profile also needs room for a nine-step sampling ray and its interpolation stencil.

Run the independent voltage scaling check with `fpm test test_tip_grid`.

## Parallel-plate reference

[Experiment report](parallel-plates.md)

```bash
mkdir -p build
gfortran -std=f2008 -Wall -Wextra -J build src/parallel_plates.f90 example/parallel_plates.f90 -o build/parallel_plates
./build/parallel_plates
```

## Planar emission and numerical checks

[Experiment report](planar-emission.md)

```bash
mkdir -p build/checks
(
for test in test_planar_emitter test_triangular_barrier test_tip_geometry test_laplace test_tip_grid test_normal_field test_cap_current; do
    gfortran -std=f2008 -Wall -Wextra -fcheck=all -J build/checks \
        src/{geometry,laplace,tip_grid,experiment_parameters,materials,emission,cap_current,normal_field}.f90 \
        "test/${test}.f90" \
        -o "build/checks/${test}" &&
        "build/checks/${test}" || exit 1
done
)
```

To plot the planar barrier, current density, and Fowler–Nordheim curve:

```bash
mkdir -p build
gfortran -std=f2008 -Wall -Wextra -J build \
    src/emission.f90 app/main.f90 -o build/field-emission-fortran
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python viz/plot_planar.py ./build/field-emission-fortran
```

The plot is saved to `build/planar-emission.png`.

## Rounded-cap sweep and tungsten slope comparison

- [Rounded-cap material sweep](cap-sweep.md) — compare integrated currents for W, Mo, and Pt at the same prescribed apex fields and geometry.
- [Tungsten slope comparison from Madanat et al.](tungsten-madanat/README.md) — calibrate radius-only slope scaling on W1 and test it on W2. The same Python analyzer runs this comparison.

With the Python environment above:

```bash
mkdir -p build
gfortran -std=f2008 -Wall -Wextra -J build \
    src/geometry.f90 src/emission.f90 src/materials.f90 src/experiment_parameters.f90 \
    src/cap_current.f90 example/cap_sweep.f90 -o build/cap_sweep
./build/cap_sweep > build/cap-sweep.csv
.venv/bin/python viz/analyze_experiments.py build/cap-sweep.csv
```

The sweep CSV records 41 apex fields per metal. The analyzer writes `build/experiments/slope-comparison.csv` and `build/experiments/experiment-comparison.png`.

## Rounded-tip electrostatics

[Experiment report](rounded-tip.md)

```bash
mkdir -p build/laplace
gfortran -O2 -std=f2008 -Wall -Wextra -fcheck=all -J build/laplace \
    src/geometry.f90 src/laplace.f90 src/tip_grid.f90 src/experiment_parameters.f90 \
    example/tip_laplace.f90 -o build/laplace/tip_laplace
./build/laplace/tip_laplace staircase > build/laplace/staircase.csv
./build/laplace/tip_laplace intersections > build/laplace/intersections.csv
```

## Surface field and current

[Compare Laplace and cosine fields on a tungsten cap](cap-laplace/README.md).

## Cap current convergence

[Compare derivative strategies](cap-convergence/README.md) on the same potential, check the exact field between spheres and estimate the limiting current.

## Full tip surface

[Where does the current originate?](surface-profile/README.md) Compare the cap and cone, locate the rings supplying 99% of the current and calculate the effective area.

## Planned benchmarks

- [Tungsten nanogap benchmark](tungsten-nanogap.md) — test the effect of anode proximity against measured currents at different gaps. Awaiting data import.
- [Gated molybdenum benchmark](molybdenum-gated.md) — compare collected current with gate-voltage measurements. Requires extraction-gate geometry and data import.
