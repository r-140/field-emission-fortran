# MV-08B.5 · Geometry dependence of space-charge screening

## Question

At the same nominal vacuum field, can the apex radius R and aspect ratio
A = H/R change the decision to neglect space charge? How well does a coarse
grid predict currents at other shapes? This extends [MV-08B.4](../mv08b4/README.md)
and retains all earlier experiments and archives.

## Design

The uniform W reference uses φ = 4.50 eV from [EV-03](../../viz/ev03_reference.py).
The sphere-on-cone cathode has a 135° cap, flank slope 0.22, flank mesh
clustering length R/4 and apex-to-plane gap d = 20 nm. H is the height
above the back disk. A uses the **radius**. The design has two disjoint sets.

| Set | R (nm) | H/R | Shapes |
|---|---|---|---:|
| Interpolation grid | 3, 4, 6 | 200, 400, 600 | 9 |
| Held out | 3.5, 5 | 300, 500 | 4 |

For each shape, set V from the unit-voltage Laplace field so that the first
cap ring on the N = 32 mesh sees 8 V/nm. Keep that V for all laws and
both solvers, including refined meshes. There is no series drop. V differs
between shapes. The first-ring field approximates the apex field.

We compare Fowler–Nordheim (FN), planar Murphy–Good (MG), curved MG and
energy-resolved (ER) emission. Each law has its own stationary Poisson
solution with a moving electron source and its own Laplace comparator.
We score the total emitted current with δ = I_L / I_P − 1. The 5% criterion
is |δ| ≤ 0.05 **within one law**. Agreement says nothing about whether the
law gives the right absolute current. The cap flux is traced to the plane.
The small flank contribution enters the emitted total only. The archived
area proxy is total current divided by the first-ring current density.
The RMS spot uses flux weights on the traced rays.

The [geometry decorator](../../viz/mv08b5.py) supplies one contour to the
surface solve, barrier profiles, launch positions and cathode intersection
tests, and the same R to the image energy. The defaults in EV-04, EV-06D
and MV-08B still reproduce the original 4 nm contour. The main controls are
N = 32 cap panels, G = 6 adaptive flux groups, 12 residence nodes per ray,
0.16 nm launch offset, 0.12 nm charge softening, and a 2 × 10⁻⁴ fixed-point
tolerance. [Runs](runs.csv) include controls, residuals, profiles and the
incoming charge at the final ER field solve. [Geometry](geometry.csv)
lists both solvers and their dimensionless relative differences.

## Results

All 52 pairs resolved (104 branches). At R = 4 nm and A = 400 the
[report](../../viz/mv08b5_report.py) compares five observables for each of
the eight branches against the B.4 W_Li reference at 20 nm (relative
tolerance 10⁻⁶).

![Poisson currents and ER Laplace excess](geometry.png)

Poisson currents in µA at H/R = 400 follow. The final column compares the
ER Laplace and Poisson currents. Markers at the same R nearly coincide in
the right panel. Lines guide the eye between calculations.

| R (nm) | V (V) | FN | Planar MG | Curved MG | ER | ER excess |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 27.910 | 0.1303 | 17.247 | 2.447 | 2.192 | 1.992% |
| 4 | 34.369 | 0.2217 | 29.086 | 7.196 | 6.500 | 3.509% |
| 6 | 45.591 | 0.4527 | 58.809 | 24.077 | 21.955 | 5.979% |

Why does doubling R increase the ER Poisson current by a factor of ten?
The identity I = (I/J₁) J₁ separates two measured changes in the simulation.
The effective area I/J₁ grows from 17.11 to 69.01 nm² (4.03×), while
first-ring density grows from 1.28 × 10¹¹ to 3.18 × 10¹¹ A/m² (2.48×).
Even in vacuum, where the first-ring field is matched exactly, the ER
density rises from 1.31 × 10¹¹ to 3.44 × 10¹¹ A/m². The barrier samples
the potential away from the surface and includes a radius-dependent image
energy. Matching the surface field alone does not match that profile.

At R = 4 nm, changing H/R from 200 to 600 changes the ER Poisson
current from 6.5064 to 6.4980 µA (about −0.13%). The radius sweep at
fixed H/R changes H, d/R, emitting area, barrier curvature and V together.
It measures the response of this matched-field family. It cannot isolate
a single curvature effect or bound the effect of aspect ratio at fixed V.

### Locating the 5% crossing

The [direct search](../../viz/mv08b5_crossing.py) solves δ(R) = 0.05 for ER
at H/R = 400 on [4, 6] nm, with the iteration tolerance tightened to 5 × 10⁻⁵.
Each new R requires a fresh field calibration and a complete paired solve.
[34 trial pairs](trials.csv) include the endpoints and two extra evaluations
0.01 nm either side of each [root](crossings.csv).

| N | G | R at δ = 5% (nm) |
|---:|---:|---:|
| 32 | 6 | 5.12273 |
| 32 | 8 | 5.13082 |
| 48 | 6 | 5.10290 |
| 48 | 8 | 5.10157 |

The 5.10–5.13 nm spread describes sensitivity to these four discretizations.
The root checks establish local brackets. They do not establish uniqueness,
a continuum error bar or a geometry-independent transition.

### Held-out predictions

The [interpolator](../../viz/mv08b5_report.py) fits each law and solver
separately. It interpolates log current bilinearly in (log R, A) on the
nine grid shapes and rejects extrapolation. [Predictions](predictions.csv)
use the four reserved shapes only for scoring. Errors below are maximum
absolute values of predicted current / directly computed current − 1.

| Law | Laplace error | Poisson error | Direct cases within 5% | Decision mismatches |
|---|---:|---:|---:|---:|
| FN | 0.628% | 0.628% | 4/4 | 0 |
| Planar MG | 0.611% | 0.574% | 0/4 | 0 |
| Curved MG | 3.643% | 3.650% | 2/4 | 0 |
| ER | 3.670% | 3.679% | 4/4 | 0 |

For example, at R = 5 nm and A = 500, ER predictions underestimate both
currents by about 3.7%. Their ratio still gives 4.861% excess, close to the
direct 4.850%. This cancellation helps the decision. Only curved MG has
held-out points on both sides of 5%. Automatic model selection stays off.

## Separate numerical checks

- [Transport](../../viz/mv08b5_transport.py) starts in vacuum, solves the
  Dirichlet system directly and replaces the full charge at every iteration.
  Each ray uses physical time, RK45 with a 0.25 fs maximum step, and central
  differences of a [Fortran scalar ring potential](../../src/mv08b5_potential.f90)
  evaluated via the arithmetic–geometric mean. The field step is 0.0002 nm
  for 13 shapes and 0.0001 nm for three repeats at H/R = 400. The
  [16 ER checks](transport.csv) meet charge and position limits of 10⁻⁵
  and 10⁻⁴ nm. Peak energy residual per electron is 3.77 × 10⁻⁵ V.
  Maximum relative differences are 3.31 × 10⁻⁶ or less in emitted current
  and 1.30 × 10⁻⁶ or less in RMS spot radius. The two solvers share the
  BEM matrix, emission law, launch quadrature and residence rule.
- The [barrier replay](../../viz/mv08b5_barrier.py) checks the charged ER
  field against the archived profile before sampling rings 1 and 8.
  It sums 48 terms in each image chain, samples the scalar potential at
  1025 logarithmically spaced distances, splines the barrier, finds both
  turning points per energy and uses 256 angular midpoints. Simpson
  integration with ε = 10t² eV spans the assumed 10 eV supply band.
  A 513-point, 128-step repeat tests the change on refinement.
  Across [26 local checks](barriers.csv), maximum relative differences
  are 9.14 × 10⁻⁸ or less in Fermi-level action, 1.29 × 10⁻⁵ in curved
  MG density and 4.93 × 10⁻⁷ in ER density. The MG check uses the same
  ER field, without a second MG closure.

## Scope and reproduction

These checks test numerical consistency of the stationary regularized model.
They retain the sphere-plane image approximation, idealized material,
finite-band supply and axisymmetry. The two sampled rings cannot validate
the entire surface. Other gaps, fields and materials need separate checks.

From the repository root, use the existing Python environment or run
`bash scripts/experiment.sh setup` once. The default regenerates the report
from the archive under `build/mv08b5/archive-report`. A full rerun requires
a C compiler and GNU Fortran and writes under `build/mv08b5`.

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv08b5
MV08B5_WORKERS=2 MV08B5_CAMPAIGN=all bash scripts/experiment.sh mv08b5
```

Other campaigns are `geometry` for the 52 pairs, `checks` for transport
and barriers on archived inputs, and `crossing` for the direct search.
[Summary](summary.json) contains maxima as fractions and counts.
[Tests](../../tests/test_mv08b5.py) cover geometry propagation, holdout
isolation, control mismatches, the ring kernel and constant-field flight.
