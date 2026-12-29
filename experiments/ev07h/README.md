# EV-07H · Independent 3D convergence and source sensitivity

## Problem definition

EV-07G solved the represented stationary Poisson/trajectory fixed point,
including non-axisymmetric patch fields, finite-harmonic beam charge, the
circuit voltage and local emission. Low iteration residuals and close
fixed/moving *total currents* do not prove spatial convergence. In
particular, increasing meridional launch groups from four to six changed
the 80 nm single-patch WKB centroid by about 7.5% relative to the old value
while changing total current by only 0.14%.

## Goal

Separate the discretization acceptance of the integrated current, beam
charge and anode optics. Independently change ten controls, three levels
per control, preserve every EV-07G emission strategy, and explicitly
retain rejected or missing configurations. A successful fixed point on
a particular grid is a necessary but insufficient condition for accepting
the physical observables.

## Short theory

A configuration is a fully stationary EV-07G solve with the represented
source weights

    q_(g,l) = I_g delta_t_(g,l) / e.

The underlying model and extraction-potential conventions are as in
[EV-07G](../ev07g/README.md). Each configuration independently rebuilds
its surface matrices and source positions and converges fixed paths, then
reintegrates and reweights the moving paths. The old fixed solution is
only a warm start for the moving stationary equations. Existing archive
rows are reused only when every control, gap, case, emission law, and
physical branch matches; matching point maps are used to recompute the
weighted footprint moments.

For anode impact coordinates x_g (2D) and collected cap current I_g, define

    w_g = I_g / sum(I_g)
    c = sum(w_g x_g)
    C = sum(w_g (x_g - c)(x_g - c)^T)
    r_rms = sqrt(trace(C))
    A = sqrt(lambda_max(C)/lambda_min(C)).

C measures **size and anisotropy**, unlike A alone. Two point maps
can have approximately the same axis ratio but very different sizes.
Also compare the flux-weighted RMS displacement of Poisson trajectories
from the configuration's Laplace trajectories, angular flux moments
m=1 and m=2, the expected cap electron population and the suppression
percentage 100*(1 - I_Poisson/I_Laplace).

Group identities do not generally correspond across resolutions.
Comparisons therefore use common physical moments, not a direct
group-by-group comparison of impact coordinates.

Let a,b be adjacent coarse/fine configurations. Relative changes use
the *fine* (b) observable as denominator, e.g.

    d_I = |I_a - I_b|/|I_b|
    d_C = ||C_a - C_b||_F / ||C_b||_F.

The centroid and differential impact RMS use absolute norms with a
nonzero absolute tolerance floor because some centers and shifts are
zero by symmetry. Suppression is compared in percentage points.

## Experiment description

Use the EV-07G synthetic equal-depression tungsten maps, unchanged
model terminal voltages at the representative measured 10 nA crossing
points, no fitting or normalization to measured current. The old
clean-W representative work-function mean/limits (4.94 eV, 4.44–5.44 eV)
are inherited from EV-07G, with provenance/assumptions there.

The following levels are applied one at a time; all other controls stay
at their EV-07G base settings (bold).

| Control | Coarse / first | Base | Fine / last | Type |
|---|---:|---:|---:|---|
| Meridional panels per cap | 24 | **32** | 48 | numerical |
| Azimuthal surface samples | **24** | 48 | 72 | numerical |
| Fourier order M | **6** | 8 | 10 | source sensitivity |
| Meridional trajectory groups | 2 | **4** | 6 | numerical |
| Angular trajectory groups | 8 | **12** | 24 | numerical |
| Gauss residence nodes | 6 | **12** | 18 | numerical |
| Plummer softening (nm) | 0.18 | **0.12** | 0.08 | source sensitivity |
| Normal launch offset (nm) | 0.20 | **0.16** | 0.12 | source sensitivity |
| Maximum scaled ODE step | 0.24 | **0.16** | 0.08 | numerical |
| Stationary tolerance | 4e-4 | **2e-4** | 1e-4 | numerical |

The captions "first/base/last" do not imply that changing a physical source
model proves convergence. M changes the width of the positive Fejer
angular mollifier as well as truncation. Launch offset changes the
classical starting position and initial energy; Plummer softening changes
the regularized density. These are **sensitivity** rather than a certified
zero-parameter limit. The meridional/azimuthal discretization continues
to enforce EV-07F's discrete equal-depression area calibration of the
work-function map; its sensitivity includes discrete map recalibration.

The **pilot** comprises all ten controls for 5 nm opposing-pair WKB and
the groups/M studies for 80 nm isolated-patch WKB. It has 12 three-level
studies and 26 unique configurations after deduplicating the base
settings. Pilot reuses four archived EV-07G configurations (five-nm
pair base, 80-nm single base, single M=10 and single six groups).
The **full** campaign also includes planar MG and curved MG, both 5/80 nm
gaps and both nonaxisymmetric maps, giving 120 studies and 252 unique
configurations. Uniform/ring axisymmetric regression remains in EV-07G.
The full campaign is available but is not claimed to have been run.

### Acceptance

All comparisons must first pass the EV-07G solver status and stationarity
gates (charge/current/flight/position residual, anode/cathode boundary,
energy error and cap flux consistency). A missing or invalid level cannot
be counted as a pass. These thresholds are numerical engineering choices
for this example, not material parameters or experimentally calibrated
error bars.

| Observable | Per-transition threshold |
|---|---:|
| Total current | 1% relative |
| Expected cap charge | 1% relative |
| Poisson current suppression | 0.10 percentage point |
| Centroid | max(0.01 nm, 1% of fine centroid norm) |
| Covariance (Frobenius norm) | 2% relative |
| Axis ratio | 1% relative |
| Differential impact RMS | max(0.001 nm, 5% of fine value) |
| Flux angular moments m=1,2 | 0.005 absolute |

Current, charge/suppression, and optical metrics each have independent
scores (largest component change divided by its tolerance) and acceptance
statuses. Numerical studies require the final adjacent interval to be
within tolerance and either both intervals pass or the score contracts.
Source sensitivities require both intervals to pass. A pass denotes
stability across these tested levels only, not a rigorous continuum
error bound. No uniform refinement-ratio assumption, fitted order or
Richardson extrapolation is imposed.

## Implementation

- [Independent runner and criterion evaluator](../../viz/ev07h.py).
- [EV-07G Model](../../viz/ev07g.py), including its native Fourier
  kernel, all three emission laws, circuit and fixed/moving solvers,
  remain unchanged. EV-07H extends the model only to shift the launch
  offset and recompute the trace-based flight-time initial guess.
- [Plotting](../../scripts/ev07h_report.py) visualizes normalized errors,
  and displays incomplete studies without imputing their values.
- [Tests](../../test/test_ev07h.py) verify one-factor designs, exact
  archived configurations, weighted covariance, independent acceptance,
  source sensitivity, and missing/failed/NaN rejection.
- Results are checkpointed after each complete solve. The manifest
  fingerprints source code and archived inputs; changed inputs or campaign
  require a fresh output directory. Failed configurations can be retried
  with `--retry-failed`; a fully recomputed baseline is available via
  `--no-archive`. Inspect the JSON acceptance status; a solver run
  completing successfully is not equivalent to a convergence pass.

Run from repository root:

```bash
bash scripts/experiment.sh setup
EV07H_WORKERS=4 bash scripts/experiment.sh ev07h
# Very expensive: both gaps, both maps and all three emission laws.
EV07H_CAMPAIGN=full EV07H_WORKERS=4 bash scripts/experiment.sh ev07h
# Explicit experiment with a fresh output directory (can be resumed):
OPENBLAS_NUM_THREADS=1 python3 viz/ev07h.py --campaign pilot --no-archive \
  --workers 4 --output build/ev07h-fresh
python3 scripts/ev07h_report.py build/ev07h-fresh
OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s test -p 'test_ev07h.py' -v
```

As in EV-07G, a C compiler and the Python scientific dependencies
are required. The experiment may take minutes or longer; the full matrix
is substantially more expensive than the pilot.

## Assumptions and compromises

- EV-07G assumptions remain: stationary expected electron population,
  synthetic maps, classical mono-normal launch, finite Fejer/Plummer
  regularization, only cap charge represented, unchanged near-normal MG/WKB.
- The optical moments describe grouped impact points, not a continuous
  optical image or a measured intensity profile.
- The meridional group representative is the inherited midpoint panel,
  whereas current weights are integrated over all panels assigned to it.
  Changing the number of groups changes the representative starting
  position and time of flight. It is not necessarily a nested quadrature.
- Source sensitivity and integration accuracy are independent. Changing
  mesh resolution at fixed group count can move representatives.
- The charge/normal-field derivative assumptions of EV-07G are held
  fixed; its separate derivative sensitivity is not refined here.
- Independent controls are necessary but not sufficient for combined
  multi-parameter convergence. Cross-law and cross-gap results are not
  inferred from an unexecuted campaign.

## Results

### Meridional groups are the limiting control

| Gap (nm) | Map | Groups | I (µA) | Expected cap beam electrons | Centroid x (nm) | RMS spot radius (nm) |
|---:|---|---:|---:|---:|---:|---:|
| 5 | Pair | 2 | 20.118380 | 0.412794 | 0 | 8.760651 |
| 5 | Pair | 4 | 20.182476 | 0.421792 | 0 | 8.054747 |
| 5 | Pair | 6 | 20.126455 | 0.399651 | 0 | 7.276833 |
| 80 | Single | 2 | 9.845295 | 1.738114 | 12.054398 | 79.758546 |
| 80 | Single | 4 | 9.884958 | 1.777560 | 15.222313 | 76.000603 |
| 80 | Single | 6 | 9.871043 | 1.732230 | 14.086411 | 71.637453 |

From four to six groups, the pair's total-current difference (relative
to the fine result) is only 0.278%, but its charge changes by 5.54%
and covariance by 22.62%. For the long-gap single patch the current
difference is 0.141%, charge difference 2.62%, centroid difference
1.136 nm (8.06% relative to the six-group value) and covariance difference
12.55%. Thus the full footprint size/shape and expected electron residence
population are not converged merely because the total forward current passes.

At n=32, the inherited grouping selects midpoint panel indices (zero-based)
[8,24], [4,12,20,28], [3,8,13,19,24,29] for 2,4,6 groups respectively.
These selections are not nested. Group current is integrated across all
members but transported from one such representative, which need not
coincide with the local current-weighted launch distribution. This is a
candidate explanation of the nonmonotone response, not yet a controlled
demonstration that changing the group representative resolves it.

### Other limiting observations at 5 nm

- Mesh 32→48: total-current difference 0.376%; covariance difference
  4.45% (limit 2%); finer mesh shifts the grouped source representatives.
- Angular groups 12→24: total-current difference 0.00587%, ratio of
  principal axes changes by 1.30%, second flux moment changes from
  0.13453 to 0.14401 (0.00949, limit 0.005). Distinguish angular
  trajectory grouping from angular quadrature of the surface.
- Launch offset 0.16→0.12 nm: expected charge changes by 1.62%,
  which is outside the chosen 1% sensitivity threshold even though
  current and optics pass. Launch offset is part of the source model.
- ODE step, nonlinear iteration tolerance and residence quadrature
  are not the leading limitations at these test settings.

### Complete pilot acceptance

All 26 unique configurations are available and pass the discrete
stationarity gates (22 EV-07H solves, four reused EV-07G solutions).
All 12 studies have all three levels. Across the 26 configurations the
largest ratios of residual to its local stopping tolerance are
0.94364 (charge), 0.02993 (current), 0.14981 (flight time) and
0.89507 (position). Maximum cathode residual is 9.72e-17 V, sampled
anode residual is zero, maximum relative trajectory energy error is
4.963e-5, and the maximum unrepresented flank fraction is 1.809e-5.

| Gap (nm) | Study | Current | Charge/suppression | Optics |
|---:|---|---|---|---|
| 5 | Meridional mesh | PASS | PASS | FAIL |
| 5 | Azimuthal surface samples | PASS | PASS | PASS |
| 5 | Fourier order | PASS | PASS | PASS |
| 5 | Meridional groups | PASS | FAIL | FAIL |
| 5 | Angular groups | PASS | PASS | FAIL |
| 5 | Time quadrature | PASS | PASS | PASS |
| 5 | Plummer softening | PASS | PASS | PASS |
| 5 | Normal launch offset | PASS | FAIL | PASS |
| 5 | Maximum ODE step | PASS | PASS | PASS |
| 5 | Stationary tolerance | PASS | PASS | PASS |
| 80 | Meridional groups | PASS | FAIL | FAIL |
| 80 | Fourier order | PASS | PASS | PASS |

Current passes 12/12, charge/suppression 9/12, optics 8/12;
all three pass simultaneously in 7/12 studies. Overall acceptance:
**FAIL**, not an incomplete sweep or a failure of the stationary solver.
For the 80 nm single-patch Fourier-order study, increasing M from
6→8→10 gives forward currents 9.884958, 9.884137, 9.883615 µA and
centroids 15.222313, 15.210079, 15.202632 nm. The small differences in
this independently varied control do not rescue the grouped-source
failures.

![Independent convergence and sensitivity gate](convergence.png)

The plotted value is the normalized tolerance ratio (1 = threshold).
For a numerical study it is the fine interval; for a source sensitivity
it is the worst of both intervals. The complete transition table is
retained so no coarse interval or failed check is hidden.

### Artifacts

- [raw.csv](raw.csv): 26 unique moving configurations, solver residuals,
  optical moments, control settings and provenance of each row.
- [studies.csv](studies.csv): 12 independent three-level study gates.
- [transitions.csv](transitions.csv): all 24 adjacent-level comparisons.
- [acceptance.json](acceptance.json): complete pilot status and tolerances.
- [manifest.json](manifest.json): recorded run fingerprint, campaign and
  archive-reuse option. The selected terminal voltage is also explicitly
  recorded in every result row.
- [ev07g-g6-impacts.csv](ev07g-g6-impacts.csv),
  [ev07g-m10-impacts.csv](ev07g-m10-impacts.csv): original EV-07G
  impact records corresponding to the two reused long-gap sensitivity
  scans, enabling independent reconstruction of full footprint covariance.
  Base impact records remain in EV-07G itself.

## Conclusion

The total forward current passes all selected independent controls,
but the expected charge and especially the footprint do not. This is
a real numerical limitation of the current grouped-beam representation,
not an indication that the Poisson fixed-point solver failed to converge.

Prioritize **EV-07I: current-weighted/adaptive launch quadrature**.
Compare the inherited uniform-panel midpoint grouping against
current-weighted surface representative positions, adaptive grouping
in strongly emitting regions, and multi-node flux quadrature. Preserve
physical surface normals, discrete current conservation, patch symmetry,
and recompute the stationary charge/trajectories for each grouping.
Check whether increasing representative count reduces the optical
differences with a sufficiently dense reference, and repeat the EV-07H
failed controls before accepting the model for arrays or microscopic
work-function maps. Launch/softening remain model sensitivities rather
than pure discretization limits, and full cross-law/combined convergence
remains open.
