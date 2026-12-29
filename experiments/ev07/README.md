# EV-07 · Uniform work function and active emitting fraction

## Problem statement

[EV-06D](../ev06d/README.md) shows that classical vacuum space charge,
including the re-traced paths, does not account for the original tungsten
nanogap discrepancy. [Li et al. (2025)](https://doi.org/10.1038/s41467-025-60607-6)
use W and Au work functions 4.5 and 5.1 eV in their model. Real crystalline
tungsten has orientation-dependent work function; contamination or a restricted
emitting region could also affect the observed currents.

EV-07 is a new experimental-validation branch, distinct from MV-07's general
Fowler–Nordheim/Poisson cancellation study.

## Objective

Retain the same measured crossing biases, EV-02 sphere-on-cone geometry,
EV-04B image/barrier calculation, EV-04C energy supply,
EV-05 bulk-shank resistance, and EV-06B transport. Preserve all three
emission laws and the previous EV-05/06B/06D predicted currents in the output.
Test representative uniform work functions without fitting them.
Determine what uniform fractional coverage of the modeled emitting
surface would be required to reproduce the measured current. Check separately
whether an increased uniform work function by itself can reach this current.

## Short theory

A work-function change enters both the barrier and (for uniform electrodes)
the contact voltage:

$$
H(x)=\phi_W-eV(x)+U_{\mathrm{image}}(x),\quad
\Delta V_c=(\phi_{Au}-\phi_W)/e.
$$

With φ supplied numerically in eV, the difference has the same numerical
value in volts. An increased cathode work function raises the barrier,
but also decreases the assumed contact offset; at fixed terminal bias
the two effects partially oppose one another. Keep ΔV_c = 0.6 V as an
ablation, not an independently measured offset.

At measured current $I_*$, the circuit imposes

$$
V_* = V_{\mathrm{app}}-\Delta V_c-R_s I_*.
$$

Do **not** substitute the unmasked overpredicting current in this relation.
Let $I_{\rm full}(V_*,q,\phi)$ be the emission from all original surface
rings. Normalize the individual group fluxes to $I_*$, deposit their charge
on the EV-06B paths, evaluate the charged field and residence times, and
iterate the charge to a fixed point $q_*$. If every local current density
is then multiplied by the same fractional coverage $\eta$, the required
value is

$$
\eta_{\rm req}=\frac{I_*}{I_{\rm full}(V_*,q_*,\phi)}.
$$

At this fraction the shape of the normalized surface current, represented
charge, circuit and emission are mutually consistent within the fixed-path
model. This is a **target-conditioned inverse diagnostic**, not the
unconstrained prediction of a fully emitting tip. A value η > 1 is
incompatible with loss of active area alone. The normalization is uniform,
not the same as a contiguous emission spot or the effective area $I/J_{apex}$.

For the forward check, solve the original EV-06B emission/charge/circuit
iteration without any normalization and with the chosen material value.
For an inverse uniform work function, find a root of
$\ln(I_{\rm full}/I_*)=0$ within a resolved scanned interval.
Do not infer a root across invalid barrier points or extrapolate outside the scan.

## Experiment description

Representative clean single-crystal W values from Derry, Kern & Worth,
[J. Vac. Sci. Technol. A 33, 060801 (2015)](https://doi.org/10.1116/1.4934685),
as tabulated in [Table I of the later study](https://doi.org/10.1149/1945-7111/ae0553):

| Scenario | Uniform Φ (eV) | Contact treatment |
|---|---:|---|
| Baseline (Li model) | 4.50 | Au−W, 0.60 V |
| W(111) | 4.44 ± 0.03 | Au−W |
| W(100) | 4.70 ± 0.06 | Au−W |
| W(110) | 5.44 ± 0.14 | Au−W, −0.34 V at central value |
| W(110) barrier-only ablation | 5.44 | Fixed 0.60 V |
| Stress control | 6.00 | Au−W; hypothetical, not a measured W value |

The clean values are representative *flat surface* work functions and
the ± entries are literature uncertainty, not uncertainty in the actual
tip. The simulations use their central values uniformly over the cap and
flank, not a crystallographic surface-orientation map, and keep the anode
value 5.1 eV from Li's model.

- **EV-07A:** all eight measured gaps, all three laws, chosen crossing
  biases (driver supports 2/10/50 nA). At Φ = 4.5 eV and at the W(110)
  central value with two contact conventions, solve for the target-conditioned
  charge and uniform coverage estimate. W(111), W(100) and the 6 eV stress
  case are separate optional scenarios.
- **EV-07B:** compare genuine unconstrained forward currents at chosen
  uniform work functions and matched bias; Poisson is solved self-consistently
  with fixed trajectories. The full EV-06D baseline remains separately reported.
- **EV-07C:** diagnose the uniform φ needed at a chosen measured crossing.
  Scan 4.44 to 10 eV, with explicit domain masks, refining the first resolved
  sign-change bracket only. This is an inverse effective parameter, not
  a material identification; no root in the valid scanned domain is retained.

## Implementation

- [ev07.py](../../viz/ev07.py) — uniform-φ decorator, contact ablation,
  conditioned Poisson, forward solve and root search.
- [ev06_tip.py](../../viz/ev06_tip.py) — existing emission evaluator accepts
  an optional φ, defaulting to the previous W value.
- [ev04.py](../../viz/ev04.py) — parameterizes the existing curved barrier
  height without changing its default.
- [test_ev07.py](../../test/test_ev07.py) — barrier shift, contact sign,
  default regression and conditioned-current flux identity.

Run from repository root (existing EV-06D dependencies):

```bash
bash scripts/experiment.sh ev07
# Reference: 8 gaps × 3 scenarios × 3 laws, 10 nA.
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev07.py \
    --cases baseline w110 w110_fixed_contact --levels 10 --workers 4

# Extend to the other clean facets, hypothetical stress, and all current levels.
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev07.py \
    --levels 2 10 50 --workers 4 --output build/ev07-full

# No-fit forward check and conditional uniform-phi inverse on extreme gaps.
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev07.py \
    --gaps 5 80 --levels 10 --cases w110 --forward --inverse --workers 2 \
    --output build/ev07-extremes
```

## Assumptions and compromises

- Work function is uniform. Actual facets, adsorbates, crystallography,
  surface dipoles, oxide barriers, lateral patch fields and atomistic
  electronic structure are not determined by the current–voltage data.
- The effective uniform fractional coverage scales every local supply
  without changing geometry, work function or electrostatics except
  through space charge. It cannot identify a physical emitting spot.
- The inverse diagnostic uses measured-current space charge (not the
  much larger overpredicting model current). Keep the no-fit forward
  predictions separate. Fixed-path transport is used for this new
  parameter study; a new re-traced calculation at each varied φ was not
  performed. At the measured currents the classical field correction
  is small, subject to the transport assumptions of EV-06.
- Prior MG/WKB/Kemble limitations and the circuit's uncertain physical
  contact offset and bulk shank resistance remain. Mask failures;
  no extrapolation of missing turning points or quantitative claims
  about contaminated tungsten from the clean data.
- This is not a fit to voltage-dependent coverage; each inferred fraction
  is an independently calculated requirement at one crossing.

## Results

These are base-resolution exploratory calculations. EV-06D independent mesh,
trajectory, source and iteration convergence is not established by this study;
its existing 10 nA results remain comparison references, not certified continuum
solutions.

![Required fractional emission coverage](active-fraction.png)

[conditioned.csv](conditioned.csv) and [summary.csv](summary.csv)
record 72 target-conditioned reference combinations, all resolved:
eight gaps, three emission laws, three scenarios at the 10 nA crossing.

| Scenario | Planar MG, median unmasked / target | Curved MG | Energy-resolved |
|---|---:|---:|---:|
| Φ=4.50, coupled contact | 15,927 | 5,417 | 4,773 |
| Φ=5.44, coupled contact | 1,272 | 262 | 238 |
| Φ=5.44, fixed contact | 991 | 191 | 173 |

The energy-resolved median required uniform coverage is 0.0211% for the
4.50 eV baseline, 0.424% for the 5.44 eV coupled-contact scenario and
0.585% when contact is held fixed. For W(110) with coupled contact the
energy-resolved required fraction ranges from 0.205% to 0.767% across gaps.
The maximum apex deficit at the target-normalized charge in all 72 cases
is about 6.13×10⁻⁶ relative (0.000613%). It is the classical ensemble
response to the measured current, not screening at the hypothetical
unmasked overprediction.

The clean-W high-work-function case strongly reduces the inferred
mismatch but does not reproduce the measured current in any of these
eight 10 nA crossings for any law. This does not exclude other work
functions on the actual contaminated or nanostructured emitter. The
contact ablation illustrates why changing the barrier alone gives an
overly optimistic reduction in this uniform-electrode model.

### EV-07B/C · Forward check and inverse uniform work function

At the same measured 10 nA crossing biases at the two extreme gaps,
all six unconstrained W(110) coupled-contact cases converge with the
original EV-06B circuit and fixed-path iteration. The root search finds
resolved uniform-φ matches in all six sampled branches.

| Gap (nm) | Law | Forward W(110) current (nA) | Required uniform Φ at full coverage (eV) |
|---:|---|---:|---:|
| 5 | Planar MG | 19,422 | 8.67 |
| 5 | Curved MG | 5,320 | 7.63 |
| 5 | Energy-resolved | 4,805 | 7.60 |
| 80 | Planar MG | 9,231 | 7.77 |
| 80 | Curved MG | 1,768 | 6.85 |
| 80 | Energy-resolved | 1,608 | 6.83 |

The forward values are unconstrained Poisson/circuit predictions rather
than the unmasked emission evaluated in the measured-current charge
state. The inverse roots assume full uniform coverage, coupled contact,
no change of shape and the same microscopic barrier/supply approximations.
The roots are approximate effective values, not independently determined
physical work functions. Their variation with gap and law also argues
against treating a single fitted Φ as an identified material property.

[Pointwise forward/conditioned output](extremes/conditioned.csv) ·
[Inverse roots and their scan brackets](extremes/inverse.csv)

## Conclusion

The uniform clean-W work-function sensitivity accounts for a meaningful
part of the discrepancy, but even the 5.44 eV no-fit W(110) scenario
overpredicts the 10 nA measurement by orders of magnitude. Neither the
uniform excess work function nor the tiny required active fraction is
an identified physical mechanism. The inverse roots at the extreme
gaps differ by about 0.77 eV for the energy-resolved calculation.
This motivates independent orientation and patch-field data, spatial
emission mapping, cathode surface characterization, and microscopic
barrier/injection validation rather than fitting a new parameter at
every gap. All previous no-fit baselines are retained.
