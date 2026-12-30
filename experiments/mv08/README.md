# MV-08A · Evidence-qualified validity atlas

## Problem statement

Different emission laws and electrostatic solvers can agree accidentally.
The four-model MV-07 current match is not a sufficient validation criterion.
A model-selection policy also needs the domain, reference hierarchy,
signed errors, numerical sensitivity and independent observables. A missing
reference calculation must never be treated as a successful comparison.

## Objective

Compile the previous experiments into a reproducible, queryable atlas,
supplement it with local current derivatives and independent classical
Poisson closures using the energy-resolved emission law, and preserve the
distinction between physical model discrepancy and numerical refinement.
This is the completed **MV-08A** stage; MV-08B completes the reference
coverage before automatic selection in MV-09.

## Short theory

At the same material, geometry and bias, define LF = Laplace + elementary FN,
LM = Laplace + planar MG, PF = Poisson + FN and PM = Poisson + planar MG.
Use signed errors `e(A,B) = A/B - 1` for positive predictions. All positive
predictions are stored by their natural logarithms, in the stated units;
evaluate the error as `expm1(log(A)-log(B))` to avoid small-current underflow.

Compare both component paths LF/LM, LM/PM, LF/PF, PF/PM and the combined
LF/PM ratio. The interaction in log space is
`(log(PM)-log(PF))-(log(LM)-log(LF))`.
A combined current agreement is flagged as cancellation if both LF/LM
and LM/PM exceed the tolerance separately and their signed log differences
oppose one another. Require every component and the combined result to
satisfy the specified observables; do not infer agreement in one observable
from agreement in another.

The local reference is the nonlinear energy-resolved WKB/Kemble integral
of [EV-04C](../ev04c/README.md), **not** an exact scattering calculation.
The classical plane diode control solves the electrostatic problem
with each of the FN, MG and energy-resolved emission laws separately:
the charge is proportional to the current of that branch, not the current
of another emission model. Planar MG is a comparator, not a universal
reference outside its barrier and supply domain. The ideal relativistic
extension of MV-07 is a mathematical domain, not validated device operation.

Define the local elasticity η_F = d ln J / d ln F and its dimensional
derivative dJ/dF = J η_F / F. For a diode at fixed gap and material use
η_V = d ln J / d ln V and dJ/dV = J η_V / V. These derivatives are
different from a slope of an FN plot. In the planar diode, dJ/dV is
differential conductance per emitting area, not total conductance.
First-ring field and effective area of the rounded tip remain the
MV-06B proxies, not independently resolved exact apex quantities.

## Experimental design

Re-use the archived datasets without changing their values or domains.

| Campaign | Points | Independent variables / conditions |
| --- | ---: | --- |
| Local planar | 800 | EV-04C scaled field 0.01–0.999, four inherited material work functions |
| Planar four-model grid | 9,072 | MV-07 classical and separately identified ideal relativistic fixed-vacuum samples |
| Ideal planar roots | 15 | MV-07C/D refined slope/field/flight diagnostics and separate ER comparison |
| New classical ER control | 64 | Fixed vacuum voltage; W 4.50/4.55 eV, Mo 4.60 eV, Pt 5.65 eV; gaps 5, 80, 500, 4000 nm; nominal fields 1, 3, 5, 7, 8 V/nm, clipped at 5 kV |
| Rounded tip | 19 | MV-06B/MV-07D, 4 nm radius, 1600 nm height, W 4.50 eV, 5/80 nm gaps; 18 paired resolved samples and one incomplete N=64 point |
| Isolated curved barrier | 203 | EV-04C sphere radius/field scan; curved MG vs ER on same barrier |
| Curved empty nanogap | 48 | EV-04C curved cap and fixed planar MG flank; two meshes, same vacuum bias |
| Axisymmetric terminal | 24 | EV-06D matched terminal bias with circuit, all three laws (72 original law rows) |
| Patchy 3D terminal | 2 | EV-07L matched terminal bias; current, spot RMS, footprint axis ratio and centroid displacement |
| Geometry / empty gap | 20 | MV-05 finest available geometry/ring pairs, fixed Laplace solution and same peak field within each pair |

The nominal local W, Mo and Pt work functions are inherited from EV-04C
and MV-06A; the W_Li label is the representative Li-type 4.50 eV W assumption.
For the geometric empty-gap archive the uniform W value is 4.55 eV
(MV-04/MV-05 and [materials](../../src/materials.f90)). No material
parameters were refit. The 64 new control centers are all within the
stated classical scan ceiling. For each, the four historical predictions
and both energy-resolved predictions are compared at the same voltage.
The same-law comparison also includes Laplace ER vs Poisson ER.

Local and control derivatives use central steps in ln F or ln V,
1e-3 and 5e-4, reduced near the SN suppression limit in the local scan.
The energy supply quadrature is evaluated at orders 32 and 64.
The local reference is cross-checked against the archived EV-04C log
current. The finite energy omitted-tail bound is separately recorded
for local and available curved rows. Numerical quadrature order and
derivative step changes are sensitivity indicators; they do not
establish a complete action, transport or physical error bound.

## Implementation and reproduction

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m unittest discover -s tests -v
bash scripts/experiment.sh mv08
```

[Atlas driver](../../viz/mv08.py) reads the archived CSVs, records SHA-256
source digests and creates the tables in `build/mv08`. It evaluates new
local predictions using the [existing supply evaluator](../../viz/ev04c_supply.py)
and new planar controls through an optional emission evaluator on the
[existing classical solver](../../viz/ev06_planar.py); the default remains
unchanged. [Report script](../../viz/mv08_report.py) plots only the sampled
domain. [Tests](../../tests/test_mv08.py) check the original solver's
default path, FN derivative, separate energy-resolved charge closure,
signs, sensitivity around thresholds and missing/cancellation behavior.
A compiler is not needed to regenerate this Python atlas. This does not
replace independent Fortran validation of the physical reference models.

## Data contract and sensitivity

- [Point catalogue](points.csv.gz): join all tables via `point_id`.
  It distinguishes campaigns, voltage definitions, geometry, material,
  source and evidence. The 24 terminal axis cases retain the original
  target current **labels**, not measured current.
- [Comparisons](comparisons.csv.gz): 190,456 rows (including deliberately
  unevaluated observables), two named models, metric, unit, log predictions,
  signed fractional error, relative log-prediction refinement changes
  and an explicit reference scope. A blank is unknown, not zero.
  Use `exp(log_candidate)` or `exp(log_reference)` for the stated
  units (e.g. nA for total current).
- [Four-model table](four-models.csv.gz): four predictions and five
  signed errors per metric at common bias or phase-space coordinates,
  log interaction, threshold and cancellation flags. The missing
  slope rows of the older grid are intentional. The direct-control
  ER branches and all other reference pairs are in the comparison table.
- [Joint screen](joint-screen.csv.gz): separate path gates and combined
  gates over all required metrics. Planar: current density, cathode
  field, elasticity and differential conductance. Rounded tip:
  emitted current, first-ring field, elasticity, effective area and
  cap-only spot RMS. If any required metric is missing, an apparent
  pass cannot promote a model. These illustrative gates use a common
  threshold (1/5/10/20%) for each relative observable; MV-09 will
  configure distinct tolerances. An absolute centroid shift in nm
  appears in the point catalogue and is not scored as a relative error.
- [Crossing intervals](crossing-intervals.csv): 1,297 source intervals
  and explicit no-pass rows from MV-06, MV-07 and EV-04C. Normalized
  `tolerance_fraction`, `coordinate`, `lo`, `hi`, `window_status`,
  plus the original source columns retain the distinct domain/edge
  conventions and the fact that current-only windows do not certify
  all observables. No crossings are interpolated from sparse tip points.
- [Manifest and summary](summary.json): campaign counts, input hashes
  and the joint 5% screen tally.

For a comparison with log predictions a,b and observed log changes s_a,s_b,
the *empirical* sensitivity interval is
`expm1(a-b-s_a-s_b)` to `expm1(a-b+s_a+s_b)`. Do not interpret it as
a guaranteed confidence interval or a certified discretization bound.
It is intentionally conservative about the correlation of the observed
changes, but cannot cover controls that were not varied. Where one
or both changes are not quantified, only the observed signed error is
scored. For example, changing energy quadrature does not refine the
FN/MG current, and the old planar root combined log-error sensitivity is
not an individual current or field error estimate.

| Screen status | Meaning |
| --- | --- |
| observed_pass_unqualified | Observed relative error within tolerance, sensitivity not quantified on both sides |
| observed_fail_unqualified | Observed relative error outside tolerance, sensitivity not quantified on both sides |
| within_refinement_screen | Entire empirical interval falls within tolerance |
| outside_refinement_screen | Entire empirical interval falls outside tolerance |
| threshold_sensitive | Empirical interval straddles a threshold |
| not_evaluated | Missing required prediction |

The joint gates are `reject_in_screen`, `hold_incomplete_or_sensitive`
or `all_screen_pass_unqualified`. None is production approval.
The field deficit in the EV-06D matched-terminal archive is not used as
a field error at equal terminal voltage; the vacuum voltages differ because
of the circuit. Preserve the EV-06D independent-control and EV-07L
meridian/azimuth evidence labels without interpreting these convergence
screens as complete error bounds for both models.

## Results

### Local field and work-function map

![Local validity map](local-law-map.png)

At a 5% tolerance, the count of points agreeing with the planar
energy-resolved current and slopes is:

| Observable | Elementary FN | Planar MG |
| --- | ---: | ---: |
| J | 0 / 800 | 223 / 800 |
| η_F | 208 / 800 | 571 / 800 |
| dJ/dF | 0 / 800 | 210 / 800 |

The planar MG current overprediction runs from 0.212% to 40.63%,
while its relative log-slope error runs from about 0.00045% to 14.52%.
A matching logarithmic slope therefore does not imply a matching absolute
derivative or current. The high field results remain within the assumed
SN and zero-temperature free-electron semiclassical model only.

### Classical energy-resolved Poisson control

![Classical Poisson ER controls](energy-resolved-controls.png)

| Observable, PM relative to PE | Signed observed error range | Within ±5% |
| --- | ---: | ---: |
| Current density | +1.025% to +8.091% | 34 / 64 |
| Elasticity η_V | −1.048% to +0.448% | 64 / 64 |
| Differential conductance per area | +1.035% to +8.540% | 37 / 64 |

In contrast, LF is lower than PE by 98.12–99.88% over these controls.
Correcting the barrier/supply may matter even after the vacuum
space-charge solver is switched to Poisson. These are control samples,
not continuum crossing estimates or error guarantees.

### Four-model validity and cancellation

![Planar validity map](planar-validity-map.png)

| Sample set | Resolved points | LF/PM current within 5% | Cancellation candidates | LM/PM current within 5% |
| --- | ---: | ---: | ---: | ---: |
| Classical planar grid | 3,564 | 0 | 0 | 3,131 |
| Ideal relativistic grid | 5,508 | 25 | 25 | 2,625 |
| Refined ideal roots | 15 | 15 | 15 | 0 |
| New classical controls | 64 | 0 | 0 | 45 |
| Rounded-tip grid/refinement | 18 | 0 | 0 | 4 |

The 15 refined roots are separate diagnostics, not 15 additional physical
devices or independent random observations. All 25 coincident current
samples on the ideal relativistic grid and all 15 refined roots are
rejected by the separate component-path criterion. The classical and
ideal relativistic grid overlap physically at lower energies but are
different transport models, not samples to pool into a probability.

![Rounded-tip validity map](tip-validity-map.png)

The fixed-vacuum rounded tip pilot retains both gaps, all four historical
models and refined points. The mesh-64, 80 nm, nominal 13 V/nm MG
calculation remains explicitly incomplete; no value is imputed or
replaced by the mesh-32 result. The atlas retains the curved and
energy-resolved hierarchy at matched terminal voltage separately, and
the isolated sphere and empty-gap curved comparisons at fixed local
field/vacuum voltage. No claim is made that the curved Poisson reference
has been independently converged at every fixed-vacuum tip point.

## Conclusion

The atlas contains 10,267 points and 9,170 four-model point gates.
At 5%, 9,169 combined LF paths are rejected on the sampled metrics and
one is held incomplete; none is approved for deployment. Some
individual shortcuts (e.g. LM/PM in weak space charge) agree on the
sampled observables, but complete numerical and physical qualification
is a separate step. The numerical count is a catalogue of model comparisons,
not a statistical estimate of prevalence in nature.

**MV-08B** should complete independently refined fixed-vacuum curved MG
and energy-resolved Poisson references for selected rounded tip cases,
including the interrupted high-field reference, bias derivatives,
collected flux and optical metrics. Then expand geometry/material
coverage and refine genuine threshold crossings; the additional
semiclassical transmission validation remains separate. Only after
those checks should MV-09 enable automatic selection for the qualified
domains. All earlier EV and MV experiments remain available unchanged.

The [MV-08B pilot and selected qualification studies](../mv08b/README.md) now provide the eight-model rounded-tip hierarchy at fixed vacuum voltage. The optical and high-field extensions remain open.
