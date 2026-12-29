# EV-05 · Can voltage losses explain the tungsten nanogap discrepancy?

## Problem statement

The three no-fit predictions of [EV-02](../ev02/README.md),
[EV-04B](../ev04/README.md) and [EV-04C](../ev04c/README.md) overpredict the
24 tungsten nanogap current-crossing observations by median factors of
18,066, 6,505 and 5,570 respectively. Could an ordinary terminal-to-vacuum
voltage correction explain that discrepancy without changing the geometry,
work function or emission law?

## Objective

Retain the planar MG, curved MG (both_anode) and energy-resolved curved
WKB + Kemble laws. Decorate each with the same static circuit model.
Compare independent contact and Ohmic estimates with the voltage losses
actually required by the measured crossing voltages. Separately test an
effective fitted constant resistance and a fitted offset plus resistance
on withheld gaps and current levels, without refitting.

## Short theory

See [contact potential and circuit coupling](../../docs/theory/electrostatics/voltage-loss.md).

For positive terminal voltage and current,

$$
V_{\mathrm{app}}=V_{\mathrm{vac}}+\Delta V_c+R_s I,\qquad
I=I_0(V_{\mathrm{vac}}).
$$

For uniform W and Au surfaces, the work-function difference gives a
representative positive contact offset of 0.6 V (4.5 eV and 5.1 eV,
[Li et al., 2025, Fig. 3 discussion](https://doi.org/10.1038/s41467-025-60607-6)).
This assumes that the recorded terminal voltage has not already been
corrected for contact potential. It is not a measured surface-potential
difference on the test apparatus.

A conical-frustum estimate for the 1.6 µm EV-02 model is
$R_{\mathrm{shank}}=\rho L/(\pi r_n r_b)$, with bulk-W resistivity taken as
5.5×10⁻⁸ Ω m near room temperature
([Cezairliyan & McClure, 1971, Table 5](https://doi.org/10.6028/jres.075A.027)).
The dimensions are the original EV-02 estimated contour; the shank length
is 1593.17 nm, the neck radius 2.828 nm and the base radius about 353.3 nm.
The resulting **27.91 Ω is only the modeled conical shank**, excluding
cap spreading, nanoscale transport, real wiring, contacts and instrument
resistance. No independently measured total series resistance is available
in the inputs used here.

At a fixed measured bias the root is solved self-consistently. At a
target current, invert the original law to get V₀ and compare the required
loss V_m − V₀; with ΔV_c fixed the equivalent series resistance is
(V_m − V₀ − ΔV_c)/I. These per-point equivalents are diagnostics, not
resistance measurements.

## Experimental design

Use the eight gap values and three first rising current-crossing voltages
(2, 10, 50 nA) saved in EV-01. Use 64 and 128 cap panels and the same
axisymmetric geometry, image approximation and planar cone-flank residual
as the preceding experiments. Compute all three laws as functions of
vacuum bias, then apply the circuit; no work-function, geometry or
emission-area parameter is adjusted.

**EV-05A — no-fit comparison.** Baseline (zero offset and resistance),
contact only, shank only, contact plus shank, and hypothetical stress
tests at 1 MΩ, 100 MΩ and 1 GΩ with contact fixed at 0.6 V. The stress
parameters are intentionally arbitrary sensitivity cases, not hardware
properties. Each resistance is constant across the eight gaps and currents.

**EV-05B — required loss.** Determine V₀(I*) for all 24 targets, then
the equivalent additive offset, and the equivalent R at fixed 0.6 V.
If ordinary ohmic loss were the only missing mechanism, R would be
independent of gap and current (within measurement and modeling error).

**EV-05C — diagnostic calibration.** Fit separately for each emission
law, using only gaps 5, 20 and 50 nm at 2 and 10 nA (6 points). Minimize
unweighted squared crossing-voltage residuals (V²) with nonnegative
parameters. In `fit_r` keep ΔV_c = 0.6 V; in `fit_delta_r` let both
offset and resistance vary. The latter is an empirical offset rather
than a physical contact potential. Predict the other 18 points without
refitting: 10 withheld-gap, 3 withheld-current and 5 withheld-both points.
These are withheld locations in the same data set, not independent
specimens. No use is made of the authors' corrected MG voltage axis.

From the project root:

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m pip install -r experiments/ev02/requirements.txt
fpm test
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s test -p 'test_ev0[2345]*.py' -v
bash scripts/experiment.sh ev05
```

The default generates the curves and verifies the circuit with the Fortran
implementation. To run just the circuit and calibrations from the
checked-in curves (default still checks the Fortran solver):

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev05.py --curves experiments/ev05/curves.csv
```

Compiler-free full reference:

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev05.py --engine reference
```

All generated outputs go into `build/ev05/`.

## Implementation

- [Voltage-dependent law decorator and curve generator](../../viz/ev05_curve.py)
  reuses EV-03 planar SN, EV-04 BEM cap profiles and sphere-plane image,
  EV-04C energy quadrature and the original area integration. Both field
  and BEM normal potential scale with the vacuum voltage; the image
  energy and work function do not. Reuse earlier control currents at
  the exact EV-04B/C crossing voltages, independently recomputing the
  middle crossing on every mesh/gap to verify identities.
- At new vacuum voltage nodes use full direct calculations. Start the
  voltage interval near a planar current of 1.5 nA to bracket all crossings.
  Interpolate log current against reciprocal voltage with monotone PCHIP.
  Refine each interval whose independently evaluated reciprocal-voltage
  midpoint differs by more than 0.5% for any law; do not extrapolate or
  discard invalid barrier panels. The midpoint tolerance is an empirical
  resolution check, not a rigorous bound between nodes.
- [Circuit solver](../../src/voltage_loss.f90) handles the two experiments
  (fixed terminal voltage and fixed target current) by bracketing the
  monotone scalar residual; it accepts an arbitrary current-law callback.
  It also provides the analytical shank integral. [Batch
  driver](../../example/ev05.f90) evaluates the monotone cubic coefficients
  generated by Python (current converted from nA to A). These are not a
  reimplementation of the underlying emission models.
- [Comparison and calibration](../../viz/ev05.py): independent SciPy
  root solving, nonnegative least-squares voltage fit, cross-language
  batch checks when using Fortran, split-aware metrics and status flags.
  Forward operating currents outside the validated interval are missing,
  not zero. A one-sided current bound conditional on monotone
  continuation is retained; inverse crossing predictions remain valid
  for scoring because all 24 targets are inside the original curves.
- [Python tests](../../test/test_ev05.py), [Fortran unit
  tests](../../test/test_voltage_loss.f90): resistance integral and units,
  contact sign, analytical roots, feedback, no-fit baseline, no
  extrapolation, calibration isolation, direct non-node checks and
  checked-in circuit closure.

## Assumptions and compromises

The additive contact estimate assumes uniform work functions and a
terminal voltage reference; the real surfaces can differ. The bulk
resistivity and conical geometry give an order-of-magnitude estimate for
the modeled shank only. It is not a measurement of total series
resistance. Actual contact or instrumentation resistance would require
independent characterization. A lumped constant R does not model
temperature-dependent or spatially distributed conductivity, nonlinear
contacts, evolving geometry or current compliance. Current-induced vacuum
space charge is not a circuit loss and is deliberately not included.
The prior three emission laws retain their respective physical
uncertainties, including the semiclassical nature of EV-04C.
Only the 24 saved crossing points are tested, not all 175 raw
EV-02 primary samples.

## Results

These are independent Python reference calculations. The new Fortran
module, batch driver and tests are supplied, but fpm/gfortran were not
available in the reference environment. The Fortran reproduction remains
open. All 35 Python EV-02/03/04/04C/05 tests passed, including 8 new EV-05 tests.
There are 16 voltage-curve tables (8 gaps × 2 meshes), each containing all
three emission laws, with seven or eight nodes. Maximum verified midpoint
relative current error is 0.363%. Direct re-evaluations at representative
inverse crossings and operating points also pass the additional 0.7% check.
Maximum change in the inverted crossing bias between the two meshes
is 0.00191 V. The interpolation and mesh checks do not establish the
accuracy of the physical models.

### EV-05A — no-fit contact and bulk shank estimate

Fine mesh, median pointwise ratio of predicted current to target, 24 points:

| Law | Baseline | Contact only | Contact + shank |
| --- | ---: | ---: | ---: |
| Planar MG | 18,066 | 15,928 | 15,913 |
| Curved MG | 6,505 | 5,585 | 5,579 |
| Energy-resolved curve | 5,570 | 4,804 | 4,799 |

At the measured 50 nA target the loss on the modeled shank is only
1.395 µV. The loss at the *predicted operating current* is recomputed
self-consistently and can be larger; no single (IR) computed from the
observed current is inserted into a forward prediction.

### EV-05B — what voltage loss would be needed?

| Law | Required offset V_m − V₀ (min–max), V | Equivalent R with ΔV_c = 0.6 V (min–max), GΩ |
| --- | ---: | ---: |
| Planar MG | 14.76–34.34 | 0.358–13.19 |
| Curved MG | 12.27–28.22 | 0.307–10.18 |
| Energy-resolved curve | 12.22–28.06 | 0.306–10.13 |

For the energy-resolved law at the 10 nA crossing:

| Gap, nm | Measured terminal voltage, V | Model vacuum voltage, V | Required loss, V |
| ---: | ---: | ---: | ---: |
| 5 | 27.4920 | 14.1772 | 13.3148 |
| 80 | 56.7724 | 32.2932 | 24.4792 |

Even at a fixed 5 nm gap the required R with ΔV_c = 0.6 V decreases from
5.81 GΩ (2 nA) to 1.27 GΩ (10 nA) to 0.306 GΩ (50 nA). For a real constant
series resistor the three values should be the same. The required losses
also depend strongly on gap. The inferred R values are seven to eight
orders of magnitude above the classical shank estimate. Large external
resistance could in principle exist, but these results do not support
one constant resistor as an explanation independent of gap and current.

![Required voltage loss and equivalent series resistance](required-loss.png)

### EV-05C — withheld prediction after calibration

All values below use the fine mesh. Fit is performed on 6 points;
held-out voltage RMS is scored on all 18 withheld crossings.

| Law | Fit with contact fixed: R, GΩ | Withheld RMS, V | Free offset, V | Free R, GΩ | Withheld RMS, V |
| --- | ---: | ---: | ---: | ---: | ---: |
| Planar MG | 2.385 | 63.14 | 19.30 | 0.227 | 5.45 |
| Curved MG | 1.915 | 50.25 | 15.27 | 0.222 | 4.71 |
| Energy-resolved curve | 1.905 | 50.00 | 15.21 | 0.220 | 4.67 |

The fixed-contact R fit predicts 50 nA at much too high voltages on
withheld current levels. The extra free offset improves crossing voltages
but is about 25 times the nominal contact difference for the
energy-resolved law and remains a model-discrepancy parameter. The fitted
energy-resolved law has withheld current RMS error of 0.534 decades for
the 18 resolved forward points even with both parameters free.
A median current ratio near unity is not proof of accurate individual
predictions.

![Independent comparisons and withheld crossing-voltage predictions](comparison.png)

The total of 1,296 operating requests includes both meshes, all three laws
and nine scenarios. 1,286 are bracketed. Ten requests, all for the free
offset/resistance diagnostic fit, fall below or above the checked voltage
interval; they are marked `outside_curve` with a conditional one-sided
current bound and no forward current score. All inverse crossing
voltages and all no-fit forward predictions are resolved; voltage
RMS uses all crossings in its group, while forward-current metrics
report their exact valid denominators.

[Direct curve nodes](curves.csv) · [Independent midpoint checks](curve-checks.csv) ·
[Inverse crossing diagnostics](crossings.csv) · [Operating points, circuit closure,
scenario and split](operating.csv) · [Scenario parameters](parameters.csv) ·
[Summary by mesh, law, scenario and split](summary.csv).

## Conclusion

The independently estimated uniform contact offset and Ohmic shank loss
do not resolve the nanogap discrepancy for any of the three emission
laws. A large fitted resistance does not generalize across current
levels. A large empirical offset plus R can partly compensate the
model discrepancy, but the offset cannot be interpreted as the ordinary
W–Au contact potential. Keep all three baselines and the no-fit circuit
control for subsequent comparisons. An independently measured terminal
voltage reference, circuit/lead resistance and microscopic tip transport
would be needed before assigning a real voltage-loss mechanism. This
result neither validates the remaining barrier model nor excludes
non-ohmic loss, space charge or further geometry and surface effects.
