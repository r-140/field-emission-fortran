# EV-06 · Can vacuum space charge explain the remaining discrepancy?

## Problem statement

The [EV-05](../ev05/README.md) no-fit circuit decorator does not reconcile
the three independent metallic emission laws with the tungsten nanogap
data of [Li et al. (2025)](https://doi.org/10.1038/s41467-025-60607-6).
The empty-gap electrostatic problem assumes zero vacuum charge. It may
overestimate the extracting field when emitted electrons are in flight.

## Objective

Quantify the error made by using Laplace instead of Poisson for the same
geometry, voltage, circuit and emission law. First validate planar
transport without a tip approximation; then add a vacuum-charge decorator
to all three EV-05 tip laws without fitting parameters to measured current.
Independently estimate the magnitude of the space charge when measured
current rather than predicted current is prescribed.

## Short theory

See [Poisson](../../docs/theory/electrostatics/poisson.md),
[coupling](../../docs/theory/electrostatics/coupling.md) and
[tip space charge](../../docs/theory/electrostatics/tip-space-charge.md).
For a cold unidirectional planar beam, $\rho=-J/v$, $v=\sqrt{2eV/m_e}$.
The exact transport branch of [Forbes (2008)](https://doi.org/10.1063/1.2996005)
relates cathode field $F_c$ to $J/J_{CL}$, and the scalar root equates
transport and local emission. The current error is

$$
\delta_I=|I_L-I_P|/I_P ,
$$

where P is the chosen Poisson reference and L uses the same law with
empty-gap electrostatics. This is not the EV-04C barrier-law error
relative to the energy-resolved reference. For a tip, charge is taken
from residence times of the emitted flux, and a BEM response restores
the conductor boundary potentials. The circuit uses the same 0.6 V
contact-offset estimate and 27.91 Ω bulk-shank estimate as EV-05. Neither
is a fitted or independently measured apparatus parameter.

## Experiment description

- **EV-06A: exact planar cold-beam transport.** Work functions are W (Li)
  4.50 eV, project W 4.55 eV, Mo 4.60 eV and Pt 5.65 eV, from the
  EV-02/05 material inputs and Michaelson's compilation
  ([1977, Table III](https://doi.org/10.1063/1.323539)). Sweep nominal
  field 1–8 V/nm in 0.05 V/nm steps at gaps 5–10,000 nm. Restrict voltage
  to ≤5 kV, and retain the positive-barrier domain. Some requested
  combinations have a truncated domain or no points. Compare elementary
  FN, planar MG and energy-resolved planar SN (curved MG tends to planar
  MG in this geometry). Refine all scanned crossings at 1%, 5%, 10%.
  Independently check zero/uniform charge and the CL potential profile.
- **EV-06B: curved-tip fixed-path Poisson response.** Reuse the eight
  EV-01 gaps and terminal voltages at 2, 10 and 50 nA, EV-02 BEM geometry,
  EV-04B spherical/anode image approximation and EV-05 circuit. Keep
  planar MG, curved MG (both_anode), and energy-resolved curved WKB +
  Kemble on the cap. The cone retains the planar MG law with its
  updated local field. For each law independently iterate the charge,
  local field, curved barrier where used, and circuit voltage.
- **EV-06C: prescribed-current diagnostic.** Normalize the empty-gap cap
  distribution to the measured current and evaluate the first Poisson
  response at its corresponding circuit voltage. Calculate the implied
  expected electron count and apex-field depression without forcing the
  emission law to reproduce the experiment.

Base tip mesh: 64 cap panels, 12 representative paths, 16 Gauss
residence-time nodes per path, launch offset 0.16 nm, softening 0.12 nm.
Combined refinement at 5 and 80 nm, at 10 and 50 nA: 128 cap panels,
24 paths, 32 nodes, launch offset 0.08 nm and softening 0.06 nm. This
changes several controls together rather than establishing independent
asymptotic convergence for each.

## Implementation

- [space_charge.f90](../../src/space_charge.f90): stable exact planar
  transport ratio and callback-based self-consistent scalar solver.
  [ev06.f90](../../example/ev06.f90): Fortran FN/MG batch driver.
- [ev06_planar.py](../../viz/ev06_planar.py): independent planar
  implementation, WKB + Kemble reference and imposed-charge controls.
- [ev02_field.py](../../viz/ev02_field.py): exposes the original BEM
  matrix for induced-charge solves without changing the original
  empty-gap calculation.
- [ev06_tip.py](../../viz/ev06_tip.py): ballistic transport, regularized
  ring source and conductor response, frozen-path iterations, prescribed
  current and numerical diagnostics.
- [ev06.py](../../viz/ev06.py): experiment, comparison tables and plots;
  default Fortran engine independently cross-checks the planar FN/MG
  batch, while the planar energy integral and tip calculation use Python.
- [test_space_charge.f90](../../test/test_space_charge.f90) and
  [test_ev06.py](../../test/test_ev06.py): regression and physics checks.

Run from repository root:

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m pip install -r experiments/ev02/requirements.txt
fpm test
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s test -p 'test_ev0[23456]*.py' -v
bash scripts/experiment.sh ev06
```

Without a Fortran toolchain, reproduce the Python-only reference:

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev06.py --engine reference --refine
```

Generated CSVs and figures are placed in `build/ev06/`. The checked-in
outputs below use the Python reference. The Fortran compilation and
cross-check were not available in the reference execution environment.

## Assumptions and compromises

- Classical, stationary, nonrelativistic, single-stream electron
  transport with zero injection velocity in the macroscopic energy
  relation; no scattering, reflection, relativistic correction, heating,
  charging of dielectric, quantum correlations or time dependence.
  Planar control retains a local planar emission barrier rather than
  recalculating it from the exact charged potential.
- Tip trajectories are obtained in the actual EV-02 Laplace geometry
  and then held geometrically fixed; residence times, field and tunnelling
  barrier respond to the deposited charge. This solves the boundary
  electrostatic response for a specified regularized source, not a full
  self-consistent trajectory/PIC problem.
- The near-surface segment before launch is not resolved, and charge
  from the residual cone current is omitted. Flag uncovered flux above
  0.5%, trajectory failures, negative potential and nonconvergence.
  The weak-response gate (10% apex-field deficit, 15% path-potential
  deficit) is a heuristic diagnostic, not numerical certification.
- The microscopic image shape and normal tunnelling approximation remain
  those of EV-04; the EV-04C accuracy qualifications still apply. The
  beam source is distinct from the tunnelling-electron image term.
- Observed-current normalization is a separate conditional first
  response, not an upper bound on space charge with unknown microscopic
  injection conditions or trapped electrons.

## Results

### EV-06A · Planar validity

![Planar transport current error](planar.png)

The 12,828 resolved sweep rows and 471 pass/fail intervals are in
[planar.csv](planar.csv) and [boundaries.csv](boundaries.csv). The
[domain table](planar-domain.csv) includes truncated and empty scans;
[profiles.csv](profiles.csv) has the independent exact transport profiles.
The planar figure floors relative errors at 10⁻¹² only for log plotting.

For W at 4.50 eV, the upper nominal field of the scanned 5% passing
interval (V/nm), rounded to two decimal places:

| Gap (nm) | Elementary FN | Planar MG | Energy-resolved planar |
|---:|---:|---:|---:|
| 5 | 8 (scan limit) | 6.67 | 6.74 |
| 20 | 8 (scan limit) | 6.17 | 6.22 |
| 80 | 8 (scan limit) | 5.75 | 5.78 |
| 500 | 8 (scan limit) | 5.27 | 5.30 |

Passing the FN vacuum-charge tolerance does not validate FN emission
physics. FN substantially underpredicts current relative to MG, so it
can underestimate the amount of emitted space charge.

### EV-06B · Tungsten nanogaps

![Tip Poisson response at 10 nA](nanogap.png)

All 72 base and 12 refined rows met the iterative tolerances and
heuristic weak-response gate. The median ratios below use the 64-panel
EV-05 baseline at identical geometry and terminal voltages; they are
not the finer EV-05 final summary.

| Law | Median Laplace / measured | Median Poisson / measured | Median pointwise current reduction | 5% pass (of 24) |
|---|---:|---:|---:|---:|
| Planar MG | 15,910 | 11,595 | 27.15% | 0 |
| Curved MG | 5,569 | 4,641 | 14.61% | 0 |
| Energy-resolved | 4,791 | 4,169 | 12.83% | 1 |

The maximum base apex-field deficit over all laws is 8.63%; the
maximum path-potential deficit is 9.16%. Omitted flank flux is below
0.020%. For the energy-resolved law the maximum relative current change
against the finer controls is 1.12% (3.71% for planar MG and 1.32% for
curved MG). No representative trajectory failed; the maximum unit-bias
energy error is approximately 2×10⁻⁶ V and the cathode collocation
boundary residual per electron is below 1.3×10⁻¹⁴ V. These checks do
not independently establish the accuracy of the frozen-path
approximation. See [nanogap.csv](nanogap.csv), [summary.csv](summary.csv),
[refinement.csv](refinement.csv) and
[trajectory-checks.csv](trajectory-checks.csv).

### EV-06C · Charge at the measured current

![Prescribed current charge diagnostic](charge-diagnostic.png)

For energy-resolved cap distributions the 24 prescribed-current base
points imply mean electron counts from 4.06×10⁻⁵ to 8.67×10⁻³ in the
represented flight paths. The maximum first-response apex-field
reduction is 0.00222% (0.00237% at the refined points). In contrast,
the model-predicted flight charge can be of order one or more electrons.
At 10 nA and a 5 nm gap, for example, the model's 66.23 µA Laplace
prediction falls to 58.02 µA, while 10 nA prescribed at the observed
bias implies a mean count of about 0.00020 electrons and a field
reduction of about 0.000397%. Values at very small average counts
must be interpreted as ensemble-mean diagnostics.

## Conclusion

Vacuum space charge is important to the *overpredicting* model, but its
classical fixed-path response does not explain the orders-of-magnitude
difference with the Li data. Under the assumed geometry, bias and
ballistic residence time, the beam associated with the observed current
would itself make only a very small macroscopic field correction.
Retain all previous no-fit controls and do not infer missing physics
solely from a small Laplace-versus-Poisson error. Before certifying
the shortcut on tips, verify self-consistent re-traced paths, injection
and near-surface charge, or use an independently validated transport
method. The [EV-06D extension](../ev06d/README.md) re-integrates the represented cap trajectories in the charged field while keeping the EV-06B results as controls. A full automatic selection rule remains a future experiment.
