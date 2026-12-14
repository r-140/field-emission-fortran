# Field Emission Experiments

Run the commands from the repository root. The Fortran examples and checks use GNU Fortran.

Edit `src/materials.f90` for metal symbols and work functions. Set the two tip geometries, field sweep, anode voltage and mesh parameters in `src/experiment_parameters.f90`, then recompile. The anode coordinate is measured from the cathode plane. Leave at least two mesh steps above the apex.

Run the independent voltage scaling check with `fpm test test_tip_grid`.

## Parallel-plate reference

Evaluate the analytic field $U/d$ for three gaps at fixed voltage. This is the reference for the numerical parallel-plate test below.

```bash
mkdir -p build
gfortran -std=f2008 -Wall -Wextra example/parallel_plates.f90 -o build/parallel_plates
./build/parallel_plates
```

## Planar emission and numerical checks

- **Planar emitter** — evaluate the Fowler–Nordheim slope and verify that current density increases with field.
- **Triangular barrier** — compare the numerical WKB integral with the analytic exponent.
- **Rounded-tip geometry** — check the spherical cap, tangent junction, and cone geometry.
- **Laplace verification** — compare with the exact parallel-plate and harmonic quadratic solutions and check the grounded intersection stencil.

```bash
mkdir -p build/checks
for test in test_planar_emitter test_triangular_barrier test_tip_geometry test_laplace; do
    gfortran -std=f2008 -Wall -Wextra -fcheck=all -J build/checks \
        src/emission.f90 src/geometry.f90 src/laplace.f90 "test/${test}.f90" \
        -o "build/checks/${test}" &&
        "build/checks/${test}" || break
done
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

- **Mesh and outer-boundary sensitivity** — refine the mesh at fixed outer radius, then move the outer boundary at fixed mesh spacing.
- **Grounded boundary comparison** — compare the staircase and intersection stencils on the same grids. Check the apex field change between the two finest meshes in each CSV.

```bash
mkdir -p build/laplace
gfortran -O2 -std=f2008 -Wall -Wextra -fcheck=all -J build/laplace \
    src/geometry.f90 src/laplace.f90 src/tip_grid.f90 src/experiment_parameters.f90 \
    example/tip_laplace.f90 -o build/laplace/tip_laplace
./build/laplace/tip_laplace staircase > build/laplace/staircase.csv
./build/laplace/tip_laplace intersections > build/laplace/intersections.csv
```

See the [electrostatics notes](../docs/architecture.md#rounded-tip-apex-field-experiment) for the geometry and boundary conditions.

## Surface field and current

[Compare Laplace and cosine fields on a tungsten cap](cap-laplace/README.md).

## Planned benchmarks

- [Tungsten nanogap benchmark](tungsten-nanogap.md) — test the effect of anode proximity against measured currents at different gaps. Awaiting data import.
- [Gated molybdenum benchmark](molybdenum-gated.md) — compare collected current with gate-voltage measurements. Requires extraction-gate geometry and data import.
