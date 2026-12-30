# MV-08B · Fixed-vacuum curved-emission reference and numerical sensitivity

## Problem statement

The [MV-08A atlas](../mv08/README.md) preserves FN/planar-MG comparisons,
but a strongly curved emitter requires a barrier that follows the
actual off-surface potential and an energy-resolved supply reference.
A fixed-terminal comparison with circuit losses is not a fixed-vacuum
comparison. The MV-06B/MV-07D fixed-vacuum results need the other two
laws, independently closed moving charge, and optical diagnostics.

## Objective

Compare all eight combinations of two electrostatic models (Laplace,
self-consistent Poisson with re-traced trajectories) and four emission
laws: elementary FN, planar MG, curved MG, and energy-resolved WKB/Kemble.
Use one common prescribed vacuum voltage, geometry and material for
each comparison. Independently vary numerical controls, evaluate bias
derivatives and retain uncompleted reference calculations explicitly.

This stage completes the selected fixed-vacuum reference **pilot** and
three-level mesh/group sensitivity studies. It does not certify every
geometry, high-field point, or independent numerical/physical error bound.

## Theory and model hierarchy

The cap barrier at its normal coordinate x is
$H_{\mathrm{eV}}(x)=\phi_{\mathrm{eV}} - \Delta V_{\mathrm{V}}(x)+U_{\mathrm{image,eV}}(x)$,
with $\Delta V$ the local self-consistent potential drop in volts.
The curved model evaluates the same inherited EV-04B sphere/plane
image approximation and the sampled off-surface potential as EV-06D.
The energy-resolved law recomputes the action at each normal-energy
deficit and integrates Kemble transmission against the zero-temperature
free-electron supply. It is not exact quantum scattering.
See [EV-04C](../ev04c/README.md) and [EV-06D](../ev06d/README.md).

The cap current uses the existing surface midpoint rings,
$I_{\rm cap}=\sum_j J_j A_j$. As in EV-06D, the curved/ER branches
retain planar MG on the flank; the elementary FN branch uses planar FN
on both cap and flank. The small flank current is included in emitted
current but is not assigned invented transport paths. Every represented
cap launch must reach the anode; intercepted/cathode-returning paths
invalidate the branch. Charge deposition uses Gauss residence-time
weights on re-traced classical Newtonian trajectories,
$N_{gk}=I_g\Delta t_{gk}/e$. Each law determines its own emitted
current, induced charge, field, full profile and paths at every iteration.

The electrical circuit is disabled (`delta=resistance=0`), so the
prescribed voltage is the actual vacuum voltage in both branches.
The classical, stationary, regularized axisymmetric ring model is
inherited from EV-06D; it is not time-dependent PIC.

## Experimental design

Use the inherited Li-type W uniform work function of 4.50 eV, tip apex
radius 4 nm and height 1600 nm, as in MV-06B. These are representative
model parameters and have not been refitted. Gap lengths are 5 and 80 nm.
Nominal first-ring fields are labels from the old **N=32 empty-gap**
solution. The same previously archived vacuum voltage is used on every
mesh; the actual Poisson field is not forced to that label.

| Campaign | Scope | Requested paired law runs | Resolved |
| --- | --- | ---: | ---: |
| Pilot | Four laws, both gaps, nominal 6/8 V/nm; 8 V/nm bias derivatives and one-factor controls at 5 nm | 69 | 69 |
| Qualification | Curved/ER, both gaps at 8 V/nm; three-level mesh/group controls and 80 nm offset/softening | 24 | 24 |
| High | 80 nm, nominal 13 V/nm, all four laws at N=32 and N=64 | 8 | 4 |

There are 101 run attempts including eight identical configurations
repeated between the pilot and qualification campaigns. The eight
repeated configurations have identical Poisson current, first-ring
field, effective area and spot RMS in the recorded results.

Base controls: N=32, six contiguous cap launch groups, 12 Gauss
residence-time nodes per group, launch offset 0.16 nm, softening 0.12 nm,
DOP853 relative tolerance 1e-7, maximum scaled time step 0.12, nonlinear
tolerance 2e-4, 129 off-surface profile points, 64 action nodes and
32 normal-energy quadrature nodes. The existing integrator also uses
its original energy and boundary residual guards.

| Independent control | Coarse / base / fine |
| --- | --- |
| Mesh (cells per cap band) | 24 / 32 / 48 |
| Cap trajectory groups | 4 / 6 / 8 |
| Time quadrature nodes per group | 8 / 12 / 16 |
| Launch offset (nm) | 0.20 / 0.16 / 0.12 |
| Ring softening (nm) | 0.16 / 0.12 / 0.08 |
| Scaled integration step | 0.18 / 0.12 / 0.06 |
| ODE relative tolerance | 2e-7 / 1e-7 / 5e-8 |
| Nonlinear tolerance | 4e-4 / 2e-4 / 1e-4 |
| Barrier profile samples | 97 / 129 / 193 |
| Action quadrature order | 48 / 64 / 96 |
| Energy quadrature order (ER only) | 24 / 32 / 64 |

The pilot changes each control separately to its fine level at 5 nm.
The qualification campaign computes both coarse and fine mesh/group
levels at both gaps, and additionally varies softening and launch offset
independently at 80 nm. The unexecuted full campaign extends two-sided
changes of all controls to both gaps. Changing launch offset and
softening probes the model/regularization, not a pure discretization
error. The N=64 high-field repeat changes several controls together
(identical to MV-07D high-field repeat); it is not an independent sweep.

For the bias derivative at nominal 8 V/nm use the prescribed geometric
offsets $V_\pm=V_0\exp(\pm h)$, h=0.01 and 0.005, independently
re-close Poisson at each offset and calculate
$$
G=\frac{I(V_+)-I(V_-)}{V_+-V_-},\qquad
\eta=\frac{\ln I(V_+)-\ln I(V_-)}{2h}.
$$
Conductance G is *total* differential conductance in A/V.

## Implementation and reproduction

[Driver](../../viz/mv08b.py), [report](../../viz/mv08b_report.py),
[tests](../../tests/test_mv08b.py). The new `CurvedPair` decorator
extends the MV-06B `PairedModel`, reuses the EV-06D emission and transport
solvers, and captures the actual ring currents from their final
profile-dependent emission evaluation. It does not reconstruct the
curved current from first-ring field alone. The older two-law
`paired` method and the defaults of all existing solvers remain intact.
Optional profile sampling, action/energy quadrature and initial mixing
controls default to the previous values.

At high field only, numerical seeds are tried from a previous same-law
current or a fraction of that law's independently computed Laplace
current, with initial mixing 0.5. They do not constrain the fixed point.
Every completed paired law result is written atomically to its own
checkpoint; source/dependency fingerprints prevent silent reuse across
changed solver versions. Wall-clock timeouts are retained as
`timeout` and do not imply lack of a physical or numerical solution.
The original pilot and high manifests retain their launch-time source
hashes; the later qualification campaign added scheduling/report
features without changing the paired physical solver. No old
experimental archive was overwritten.

From the repository root:

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m unittest discover -s tests -v
bash scripts/experiment.sh mv08b
MV08B_CAMPAIGN=qualification bash scripts/experiment.sh mv08b
MV08B_CAMPAIGN=high MV08B_TIMEOUT=600 bash scripts/experiment.sh mv08b
```

By default the launcher uses the native ring evaluator (requires a C
compiler), as in earlier MV-06/07. For explicit SciPy-only execution
omit `--native` when calling the Python driver directly. Output is
`build/mv08b-{campaign}`; choose a fresh output directory if the source
or dependency revision differs. The `MV08B_WORKERS` setting adjusts
parallelism, `MV08B_TIMEOUT` sets seconds per pair (300 default), and
`MV08B_RETRY=1` retries failed/timeout checkpoints in the same revision.
A longer timeout is not itself a convergence criterion. The optional
`MV08B_CAMPAIGN=full` requests the larger campaign; it has not been
completed here. Independent Fortran compilation/validation is still open.

## Results

### Fixed-vacuum emission hierarchy

![Eight-model fixed-vacuum comparisons](pilot/hierarchy.png)

Total emitted currents, µA (stationary base grid):

| Gap nm | Nominal V/nm | Vacuum V | Poisson FN | Poisson planar MG | Poisson curved MG | Poisson ER |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 6 | 15.4378 | 0.003388 | 0.644791 | 0.051569 | 0.047373 |
| 5 | 8 | 20.5837 | 0.114958 | 16.1927 | 3.75583 | 3.39233 |
| 80 | 6 | 36.5933 | 0.007771 | 1.44525 | 0.116090 | 0.106387 |
| 80 | 8 | 48.7910 | 0.249350 | 31.5057 | 8.05099 | 7.27699 |

At nominal 8 V/nm planar MG predicts 4.77 times (5 nm) and 4.33 times
(80 nm) the energy-resolved Poisson current. The curved MG correction
reduces the discrepancy to +10.72% and +10.64%, respectively. For
the two 6 V/nm cases, curved MG remains +8.86% and +9.12% above ER.
These are differences among the modeled currents and not errors
against a measured current.

The archived FN and planar MG base currents agree with their rerun
pilot values within 6.4e-7 percent on 16 historical checks. At the high
point the changed numerical seed/mixing reproduces the older two base
currents within 0.0002%. Thus no historical law was replaced.

### Differential response and optical diagnostics

![Bias derivatives](pilot/derivatives.png)

At nominal 8 V/nm:

| Gap nm | Poisson ER spot RMS nm | Poisson planar MG spot RMS nm | Poisson ER dI/dV (µA/V) | Laplace ER dI/dV (µA/V) |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 6.12157 | 7.73790 | 2.06173 | 2.12613 |
| 80 | 73.5841 | 84.2320 | 1.80439 | 1.95250 |

The 16 two-step derivatives resolve; the largest absolute observed
conductance step change is about 0.1532%. At 80 nm the Laplace ER
current differs from Poisson ER by +4.596%, inside a 5% current-only
screen, but the differential conductance differs by +8.208%; it is
rejected by the joint observable screen. At 5 nm, 8 V/nm, Laplace ER
passes the observed joint screen at 5%, but is not qualified for
automatic model selection.

The returned first-ring field is not an independently resolved exact
apex field; emitting area is the proxy $I/J_{\rm first}$. Optical
RMS and weighted flight time describe the represented cap flux only;
the additional R90 is a discrete group-radius quantile, not a
continuous spot contour. The collected current is the sum of
represented launch currents reaching the anode (flank not traced).
All resolved pilot branches have at most 2.34e-5 uncovered fraction
of emitted Poisson current. The high field base branches have at
most 0.001383 uncovered fraction; both are below the inherited
0.005 transport gate.

### Independent refinement screens

![One-factor 5 nm sensitivity](pilot/sensitivity.png)

![Three-level mesh/group sensitivity](qualification/three-level.png)

Poisson energy-resolved current and cap spot RMS changes:

| Gap nm | Control | Current coarse→base | Current base→fine | RMS coarse→base | RMS base→fine |
| ---: | --- | ---: | ---: | ---: | ---: |
| 5 | Mesh | +0.654% | +0.577% | −7.493% | +3.397% |
| 5 | Groups | −0.0365% | +0.0644% | −9.679% | +3.935% |
| 80 | Mesh | +0.431% | +0.435% | −4.316% | +1.102% |
| 80 | Groups | −0.0789% | +0.0702% | −5.397% | +1.862% |

Using illustrative 5% criteria for currents, area and spot RMS and 1%
for first-ring field, 68 of the 80 complete three-level
solver/law/control/observable screens fall within both consecutive
transitions. The other 12 are **all optical RMS**, not current,
first-ring field or area. Forty additional offset/softening
observable rows have only two levels and are explicitly incomplete
as three-level tests. The last fine transition alone would conceal
the larger coarse-to-base spot changes. This is measured numerical
sensitivity, not a proof of convergence or of asymptotic error bounds.

### High-field attempt

![High-field base comparison](high/hierarchy.png)

80 nm, nominal 13 V/nm, 79.28545 V, N=32:

| Emission law | Laplace µA | Poisson µA |
| --- | ---: | ---: |
| FN | 19.6173 | 19.0058 |
| Planar MG | 1910.61 | 645.569 |
| Curved MG | 1028.65 | 445.667 |
| Energy-resolved | 824.098 | 407.463 |

The curved ER same-law Laplace current is +102.25% higher than
Poisson ER, and Poisson planar MG is +58.44% higher than Poisson ER.
All four base-grid pairs resolved. All four N=64 paired runs exceeded
the 180-second per-run limit. No refined model prediction is
imputed; the older MV-07D partial FN log is left unchanged in its
own evidence record. The high-field point therefore remains
unqualified numerically. A longer runtime and better numerical
continuation/preconditioning are needed before extending the domain.

## Data contract

Each subfolder [pilot](pilot/), [qualification](qualification/) and
[high](high/) contains recorded CSVs, plots, source manifest and
summary. Key tables:

- `runs.csv`: one row per requested pair, fixed voltage and all
  controls; distinct Laplace and Poisson status, residuals, fields,
  currents, cap profile/launch flux and impacts where resolved.
- `predictions.csv`: all eight named branches at common bias;
  qualification runs include only the selected curved/ER branches.
- `comparisons.csv`: signed relative errors vs each selected same-law
  or same-solver comparator and Poisson ER. Blank is unknown.
- `path-gates.csv`: both component paths and combined result for a
  Laplace approximation; flag opposing errors rather than promoting
  compensated current matches.
- `joint-screen.csv`: require current, collected current, first-ring
  field, effective area, spot RMS, conductance and elasticity. For a
  combined shortcut require both paths for every observable. A
  failure rejects the sample; an unavailable observable precludes a
  pass. An observed pass does not imply an error bound.
- `sensitivity.csv`, `three-level.csv`: measured changes; the high
  combined repeat is explicitly distinguished from one-control studies.
- `derivatives.csv`, `derivative-comparisons.csv`: two independent
  voltage intervals per fixed-geometry bias; available in pilot only.
- `historical-checks.csv`: direct matched-control FN and planar MG
  regressions where those old models were run.

All the evidence remains tied to its source campaign; the ideal planar
maps and EV-06D/EV-07L matched-terminal references of MV-08A are not
substituted for the new fixed-vacuum estimates.

## Conclusion and remaining work

The four-law fixed-vacuum hierarchy and selected independent numerical
tests are now available. The project still needs tighter optical
resolution/group quadrature, the unresolved N=64 high-field comparison,
independent low-energy and semiclassical transmission qualification,
actual threshold crossings and expanded geometry/material sweeps.
Complete those before production automatic selection in MV-09. Until
then, even an observed pass is empirically qualified only within its
sample and is never a universal recommendation.
