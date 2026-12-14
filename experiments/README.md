# Field Emission Experiments

Start with the exact field between plates, check the emission law, then add curvature and solve for the field on the metal. The last step asks whether a cosine profile gives the same current as the numerical field.

| Physical question | Experiment | Quantity to inspect |
| --- | --- | --- |
| Does the field scale inversely with separation? | [Parallel plates](#parallel-plate-reference) | Field in V/m |
| Does the barrier give the expected emission law? | [Planar emitter and WKB](#planar-emission-and-numerical-checks) | Slope and barrier exponent |
| How much does the work function change the current? | [Material sweep](cap-sweep.md) | Cap current at fixed apex field |
| Can radius alone explain two measured slopes? | [Madanat tungsten tips](tungsten-madanat/README.md) | Prediction error on W2 |
| How sensitive is the apex field to the numerical domain? | [Rounded tip](#rounded-tip-electrostatics) | Field enhancement and mesh change |
| How much does the assumed field profile matter? | [Laplace versus cosine](cap-laplace/README.md) | Two cap currents at matched pole field |

Run the commands from the repository root. The Fortran examples and checks use GNU Fortran.

Edit [materials](../src/materials.f90) for metal symbols and work functions. Set the two tip geometries, field sweep, anode voltage and mesh parameters in [experiment parameters](../src/experiment_parameters.f90), then recompile. The anode coordinate is measured from the cathode plane. The axial derivative requires two mesh steps above the apex. The cap profile also needs room for a nine-step sampling ray and its interpolation stencil.

Run the independent voltage scaling check with `fpm test test_tip_grid`.

## Parallel-plate reference

**Question.** Can we recover the field before introducing tip curvature? For ideal plates at $0$ and $U$, the potential is linear in height and $F=U/d$. At 1000 V the gaps 0.1, 0.5 and 1 mm give 10, 2 and 1 MV/m. Doubling a gap halves the field.

**Implementation.** The [analytic example](../example/parallel_plates.f90#L12) converts millimeters to meters. The [numerical test](../test/test_laplace.f90) independently checks the linear solution of the [axisymmetric solver](../src/laplace.f90#L18).

```bash
mkdir -p build
gfortran -std=f2008 -Wall -Wextra example/parallel_plates.f90 -o build/parallel_plates
./build/parallel_plates
```

## Planar emission and numerical checks

| Check | What should hold? | Implementation |
| --- | --- | --- |
| Planar emission | At fixed $\phi$, $J$ increases with $F$. The slope of $\ln(J/F^2)$ against $1/F$ is $-B\phi^{3/2}$. | [Log density](../src/emission.f90#L16), [slope test](../test/test_planar_emitter.f90), [plot](../viz/plot_planar.py) |
| Triangular barrier | Does numerical WKB integration recover the exponential term? Compare $2\int \sqrt{2mU(x)}\,dx/\hbar$ across the barrier with $B\phi^{3/2}/F$. | [Barrier integration](../test/test_triangular_barrier.f90#L20), [model exponent](../src/emission.f90#L39) |
| Rounded tip | Do the cap and cone meet with a common tangent? A jump in the normal would distort the local field. | [Surface coordinates and normals](../src/geometry.f90#L49), [geometry test](../test/test_tip_geometry.f90) |
| Laplace solver | Can the stencil reproduce a linear potential and a harmonic quadratic? Check the grounded intersections separately. | [Solver](../src/laplace.f90#L18), [reference solutions](../test/test_laplace.f90) |
| Voltage scaling | Doubling voltage should double the apex field and preserve enhancement at fixed geometry. | [Grid test](../test/test_tip_grid.f90) |
| Field reconstruction | A known polynomial gives exact directional derivatives on the axis and off grid. | [Derivative test](../test/test_normal_field.f90) |
| Cap integration | Wrapping a field model must preserve its current and record one evaluation per ring. | [Decorator test](../test/test_cap_current.f90) |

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

**Question.** How much of the apparent field enhancement comes from the tip shape, and how much from the grid? The [grid builder](../src/tip_grid.f90#L13) grounds the metal, solves for the potential, and estimates the axial derivative at the pole. Enhancement is $\beta=F_{\rm apex}/(U/H)$, where $H$ is the cathode-to-anode distance, including the tip height.

1. [Refine the mesh](../example/tip_laplace.f90#L20) at outer radius 800 nm. Compare 8, 16, 24 and 32 cells per apex radius.
2. [Move the outer boundary](../example/tip_laplace.f90#L24) at 16 cells per radius. Compare the 800 nm row with the final two rows at 1200 and 1600 nm. These last rows do not belong to the refinement series.
3. Compare identical rows between modes. The staircase grounds grid nodes inside the metal. The [intersection stencil](../src/tip_grid.f90#L70) also uses distances to the curved boundary. A small change on refinement alone cannot rule out a boundary bias.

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

## Cap current convergence

[Compare derivative strategies](cap-convergence/README.md) on the same potential, check the exact field between spheres and estimate the limiting current.

## Full tip surface

[Where does the current originate?](surface-profile/README.md) Compare the cap and cone, locate the rings supplying 99% of the current and calculate the effective area.

## Planned benchmarks

- [Tungsten nanogap benchmark](tungsten-nanogap.md) — test the effect of anode proximity against measured currents at different gaps. Awaiting data import.
- [Gated molybdenum benchmark](molybdenum-gated.md) — compare collected current with gate-voltage measurements. Requires extraction-gate geometry and data import.
