# EV-07I · Current-weighted and adaptive electron launch quadrature

## Problem definition

[EV-07H](../ev07h/README.md) established that small changes in total
forward emission cannot certify convergence of spatial charge and electron
optics. The previous representative for every meridional block was its
geometric midpoint panel, even if local emission is strongly concentrated
at one edge. The 5 nm opposing-patch 4→6 group transition changed total
current by 0.278% and the footprint covariance by 22.62%. The long-gap
single-patch centroid changed by 1.136 nm.

## Goal

Compare the existing midpoint source with two conservative source
quadratures while retaining the same stationary Fourier-Poisson field,
three emission laws, circuit, synthetic maps, anode plane and cap-only
space-charge assumption. Test whether finer source quadrature reduces
the current, charge and footprint changes, without silently dropping
failed configurations. Recheck independent mesh and angular grouping
after the initial group-count comparison.

## Short theory

A local surface quadrature element at meridian/azimuth index (i,k) has
integrated current I_ik = J_ik dS_ik. For a meridional block and angular
sector g, let a_kg be nonnegative angular assignment fractions. These
are nearest equally spaced angular-sector assignments; exact ties are
split evenly and sum to one per surface angular sample. Then

    I_g = sum_(i,k in g) a_kg I_ik,
    s_g = sum_(i,k in g) a_kg I_ik s_i / I_g,
    alpha_g = alpha_center + sum_(i,k in g) a_kg I_ik delta_alpha_k / I_g.

The angular average uses a signed, wrapped displacement relative to the
sector center, not an arithmetic average across the 0/2pi discontinuity.
If a group has exactly zero current, its geometry is a finite midpoint
fallback and its contribution to space charge is zero. All assignments
preserve sum(I_g) = sum(I_ik) over the cap and the discrete first
meridional current moment. The first angular coordinate moment in each
sector is preserved, but higher global Fourier flux moments generally
are not.

For EV-07I-A (weighted) the meridional blocks remain the inherited
uniform-index blocks. For EV-07I-B (adaptive), the vacuum emission
solution defines a nonnegative monitor density over panels:

    monitor_i = 0.15 / n
                + 0.60 * F_i / sum(F)
                + 0.25 * G_i / sum(G),

where F_i is integrated meridional ring current and G_i is a discrete
local variation of current density multiplied by the panel area.
The variation includes differences of J between adjacent meridional
panels and adjacent periodic azimuth samples. If a component vanishes
its normalized monitor is uniform. These monitor coefficients are
numerical design choices, not material parameters. Integer contiguous
blocks approximately equidistribute the monitor, with at least one
panel per block. The partition is shared across azimuth sectors for
exact patch symmetry and remains fixed during the stationary iteration.
The **representative position and current weight** in every block are
recomputed from the actual charged emission on every iteration.
This provides multiple launch nodes concentrated in active regions
at a fixed total trajectory budget, rather than dynamically changing
the number or labels of trajectories inside the nonlinear solve.

The meridional arc coordinate is interpolated onto the piecewise-linear
BEM cap. The smooth cap normal is interpolated from the adjacent
collocation normals and renormalized. The patch boundary value is
interpolated linearly in meridian and by Fourier series in azimuth;
the initial normal launch offset is the inherited 0.16 nm. This avoids
placing a Cartesian centroid inside the conductor. The interpolated
boundary value is an approximation between collocation centers, not a
new exact off-collocation boundary solution.

The previous field and charge weights are used to calculate emission;
then the chosen quadrature defines a new source, the Newton trajectories
are integrated to the anode, and the residence weights are rebuilt:

    q_g,l = I_g * delta_t_g,l / e.

Here q is the expected electron count and delta_t is a Gauss
residence-time weight. Mixing updates the source coordinates, charges,
flight times and total current. The solver checks the EV-07G stationary
residuals and an additional launch-position residual against the same
position tolerance. In a separate final trace the moving solution's
launch positions are held matched in the zero-beam-charge Laplace
field. The reported RMS differential impact displacement therefore
compares identical launch coordinates, not two different quadrature
nodes. The actual vacuum footprint is separately calculated from the
vacuum emission weights and vacuum launch nodes.

## Experiment description

Synthetic W work-function maps and operating points are inherited from
EV-07G (4.94 eV reference, 4.44–5.44 eV representative bounds; see
[EV-07G provenance](../ev07g/README.md)). No new material parameter
or current fitting is introduced.

- Primary pilot: WKB/Kemble energy-resolved emission, 5 nm opposing
  pair, meridional groups 2, 4, 6, 8, both new methods. Reuse 2/4/6
  midpoint solutions from EV-07H.
- Long-gap pilot: 80 nm isolated patch with groups 4 and 6 for the new
  methods; archived midpoint groups 2/4/6. This is a pairwise sensitivity
  of the new methods rather than a three-level convergence claim.
- Targeted refinement: 5 nm opposing pair, 12 groups for both methods.
  Independently change angular groups from 8 to 12 to 24 and mesh from
  24 to 32 to 48 at eight adaptive groups. These use the already computed
  adaptive eight-group base and six extra configurations.
- All other controls remain unchanged: 32 cap panels, 24 surface azimuth
  samples, M=6, 12 angular trajectory groups, 12 Gauss time nodes,
  0.12 nm Plummer softening, normal launch offset 0.16 nm,
  maximum scaled ODE step 0.16 and tolerance 2e-4.
- The full runner exposes 216 configurations across both nonaxisymmetric
  maps, both gaps and all three existing laws, including independently
  varied mesh/angular grouping controls. It is not claimed to have been
  run here.

Use the independent [EV-07H criteria](../ev07h/README.md): 1% current,
1% expected source charge, 0.10 percentage point suppression,
1% centroid with 0.01 nm floor, 2% footprint covariance, 1% axis ratio,
5% RMS differential impact with 0.001 nm floor and 0.005 flux moments.
All relative changes use the finer result as denominator. The numerical
three-level gate requires a passing fine transition and either a passing
coarse transition or a decreasing normalized score. Two-level sensitivity
is reported separately. Additionally record absolute differences between
the quadrature's angular flux moments and the originating discrete
surface emission moments: stability across group counts alone can
otherwise mask a persistent angular quadrature bias.

## Implementation

- [Weighted/adaptive source and moving solver](../../viz/ev07i.py)
  extends EV-07G's native Fourier-Poisson model without editing it.
- [EV-07G transport](../../viz/ev07g.py), [EV-07F surface emission](../../viz/ev07f.py)
  and all previous tests/results are preserved.
- [EV-07H acceptance metrics](../../viz/ev07h.py) are reused.
- [Targeted refinement runner](../../scripts/ev07i_refinement.py) and
  [report](../../scripts/ev07i_report.py) preserve checkpoints and
  both passing and failing transitions.
- [Tests](../../test/test_ev07i.py) verify current and meridional first
  moment conservation, angular shares, exact one-node-per-cell limit,
  surface placement, normals, adaptation, symmetry and archive consistency.

From the repository root, with the same Python/C dependencies as EV-07G:

```bash
EV07I_WORKERS=4 bash scripts/experiment.sh ev07i
OPENBLAS_NUM_THREADS=1 python scripts/ev07i_refinement.py --workers 4
python scripts/ev07i_report.py build/ev07i-pilot --refinement build/ev07i-refinement
# Very expensive optional cross-map / cross-law campaign:
EV07I_CAMPAIGN=full EV07I_WORKERS=4 bash scripts/experiment.sh ev07i
OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s test -p 'test_ev07i.py' -v
```

The raw, impact and history records are checkpointed per configuration.
The source/input fingerprint includes the EV-06 operating-point CSV
and the EV-07H archive. Choose a fresh output directory if input or
campaign changes. The pilot supports `--retry-failed`; delete no old
data simply to obtain a passing report.

## Assumptions and compromises

- The stationary ensemble, finite-harmonic Fejer density, regularization,
  cap-only transport and local emission barrier assumptions are the same
  as EV-07G. These are grouped classical trajectories, not time-dependent
  PIC or a microscopic launch-energy distribution.
- The adaptive monitor favors current and current-density variation,
  not explicitly the leverage of the low-current tails on optical
  second moments. One weighted representative per block still loses
  within-block variance. More nodes and/or higher-moment quadrature may
  be required; the 12-group case is a finer **control**, not an exact
  ungrouped reference.
- Freezing partitions constructed from vacuum flux avoids discontinuous
  changes of labels in the nonlinear solver. It does not adapt topology
  to large changes in emission under space charge.
- Changing mesh also changes the discrete work-function area calibration
  and adaptive partitions; the source-weighted first moment is not a
  guarantee of mesh convergence.
- Interpolated launch normals/patch boundary values are a numerical
  approximation whose near-surface accuracy is not separately certified.
- All optics refer to represented cap flux at the numerical anode.
  Source changes, launch offset and softening must still be independently
  validated before using the model for measured microscopic distributions
  or arrays.

## Results

### Pilot: 5 nm opposing pair

All eight new pilot stationary configurations successfully converged.

| Groups | Method | Current (µA) | Expected cap electrons | RMS spot radius (nm) |
|---:|---|---:|---:|---:|
| 2 | Midpoint | 20.118380 | 0.412794 | 8.760651 |
| 4 | Midpoint | 20.182476 | 0.421792 | 8.054747 |
| 6 | Midpoint | 20.126455 | 0.399651 | 7.276833 |
| 2 | Weighted | 20.066094 | 0.369262 | 5.854507 |
| 4 | Weighted | 20.109499 | 0.384422 | 6.474032 |
| 6 | Weighted | 20.111929 | 0.388392 | 6.672931 |
| 8 | Weighted | 20.115541 | 0.389938 | 6.751934 |
| 2 | Adaptive | 20.111033 | 0.381064 | 6.246481 |
| 4 | Adaptive | 20.117039 | 0.388332 | 6.603903 |
| 6 | Adaptive | 20.120822 | 0.389901 | 6.697312 |
| 8 | Adaptive | 20.119271 | 0.391161 | 6.778280 |

The zero centroid is preserved by symmetry. Both new strategies
reduce the strong optical fluctuations observed with geometric midpoint
grouping. For the 4→6 transition:

| Method | Current change (%) | Charge change (%) | Covariance change (%) |
|---|---:|---:|---:|
| Midpoint | 0.27835 | 5.54008 | 22.61800 |
| Weighted | 0.01208 | 1.02206 | 5.80565 |
| Adaptive | 0.01880 | 0.40246 | 2.73203 |

The adaptive method moves the optical error from 11.31 times the chosen
tolerance to 1.37 times. The 6→8 covariance changes are 2.30% and
2.33% for weighted and adaptive, still just outside the 2% gate.
A stable total current is not enough to mark the group study as passed.

For eight adaptive groups the partition is [0,4,6,8,9,10,12,15,32]
on the 32-panel cap. In this example it gives greater meridional
resolution to the strongly emitting central region. The final block
covers a long weak-emission tail, which can still influence second
moments and requires control.

### Independent mesh and angular grouping repair at eight adaptive groups

| Mesh | Current (µA) | Expected cap electrons | RMS spot radius (nm) |
|---:|---:|---:|---:|
| 24 | 19.951076 | 0.387991 | 6.780760 |
| 32 | 20.119271 | 0.391161 | 6.778280 |
| 48 | 20.203278 | 0.392672 | 6.768519 |

For 32→48 panels the relative current change is 0.416%,
charge change 0.385%, and covariance change 0.307%: all pass.
The earlier EV-07H midpoint four-group covariance difference was
4.45%. This tests the new strategy at a larger group budget, not the
isolated effect of weighting at equal group count.

| Angular groups | Current (µA) | Axis ratio | Grouped second flux moment | Surface second moment | Absolute moment error |
|---:|---:|---:|---:|---:|---:|
| 8 | 20.118679 | 1.240979 | 0.155068 | 0.143063 | 0.012005 |
| 12 | 20.119271 | 1.236008 | 0.152024 | 0.143130 | 0.008893 |
| 24 | 20.120535 | 1.220373 | 0.143291 | 0.143291 | 2.78e-17 |

Surface azimuth sampling is held at 24. With 24 trajectory sectors no
angular cells are merged; the represented flux moments reproduce the
discrete surface integral to floating-point rounding error, unlike
8/12 sectors. This identity does not establish convergence of the
angular *surface* sampling itself. The 12→24 change still fails the
EV-07H optical gate, primarily due to the second flux moment (and axis
ratio). The current/charge gates pass.

### Twelve-group controls

| Method | Groups | Current (µA) | Expected cap electrons | RMS spot radius (nm) |
|---|---:|---:|---:|---:|
| Weighted | 12 | 20.116666 | 0.391335 | 6.819659 |
| Adaptive | 12 | 20.118206 | 0.391876 | 6.819296 |

The 6→8→12 group studies both pass all three independent gates
at fixed angular sampling/grouping and other numerical controls.
The final covariance changes are 1.961% (weighted) and 1.178%
(adaptive). The twelve-group RMS radii differ by about 0.0053%.
This is a strong internal consistency check, not an extrapolation to
an ungrouped or continuum reference. In particular the 12-sector
angular flux moment bias remains, even if the meridional study passes.

![Flux-weighted launch-node locations](launch-quadrature.png)

The plotted coordinates and marker sizes are the actual converged
launch quadrature and represented group currents. The adaptive
partition concentrates the same budget of trajectories in the region
of strong emission rather than spending equal meridional spacing on
weakly emitting parts of the cap.

### 80 nm isolated patch

The adaptive 4→6 group change is much smaller than the midpoint
control. The old/new centroid differences are 1.135902 and 0.036899 nm,
respectively, a factor of about 30.8. The adaptive current and charge
changes are 0.00875% and 0.3693%, vs 0.1410% and 2.6169% for midpoint.
Covariance still changes by 2.928% for adaptive, vs 12.555% for midpoint.
This is substantial improvement but not complete optical convergence.
The test for the new strategies is only a two-level sensitivity, which
must not be treated as a three-level convergence pass.

| Groups | Method | Current (µA) | Expected cap electrons | Centroid x (nm) | RMS spot radius (nm) |
|---:|---|---:|---:|---:|---:|
| 2 | Midpoint | 9.845295 | 1.738114 | 12.054398 | 79.758546 |
| 4 | Midpoint | 9.884958 | 1.777560 | 15.222313 | 76.000603 |
| 6 | Midpoint | 9.871043 | 1.732230 | 14.086411 | 71.637453 |
| 4 | Weighted | 9.860804 | 1.690337 | 14.141943 | 65.697000 |
| 6 | Weighted | 9.864290 | 1.700855 | 14.278684 | 67.112551 |
| 4 | Adaptive | 9.865464 | 1.699182 | 14.303723 | 66.595571 |
| 6 | Adaptive | 9.866328 | 1.705479 | 14.340623 | 67.593220 |

Both new methods meet the current and charge/suppression criteria on
this interval. Weighted covariance difference is 4.175%, adaptive
2.928%; neither reaches the 2% optical threshold at 80 nm. The adaptive
centroid difference 0.0369 nm is inside the threshold of 0.1434 nm.

![Group-count convergence](group-convergence.png)

### Coverage and acceptance

All 12 new pilot and all six new refinement configurations are
stationary and valid (18/18); six original midpoint rows are included
as comparison controls. Maximum new charge/current/flight residual
ratios to their local tolerance are 0.164, 0.039 and 0.160.
Maximum path position residual is 0.001052 nm; maximum launch
position residual is 0.00001378 nm. Maximum trajectory energy error
relative to vacuum voltage is 4.775e-5.

The twelve reported gates comprise three passing three-level studies,
seven failing three-level studies, and two failing pairwise optical
sensitivities. All twelve pass current, nine pass charge/suppression,
and three pass the entire optical gate. The failed coarser series
remain in the archive even where finer series pass.

| Test | Current | Charge/suppression | Optics |
|---|---|---|---|
| 5 nm midpoint 2/4/6 | PASS | FAIL | FAIL |
| 5 nm weighted 2/4/6 | PASS | FAIL | FAIL |
| 5 nm adaptive 2/4/6 | PASS | PASS | FAIL |
| 5 nm weighted 4/6/8 | PASS | PASS | FAIL |
| 5 nm adaptive 4/6/8 | PASS | PASS | FAIL |
| 5 nm weighted 6/8/12 | PASS | PASS | PASS |
| 5 nm adaptive 6/8/12 | PASS | PASS | PASS |
| 5 nm adaptive mesh 24/32/48 at 8 groups | PASS | PASS | PASS |
| 5 nm adaptive angular groups 8/12/24 at 8 groups | PASS | PASS | FAIL |
| 80 nm midpoint 2/4/6 | PASS | FAIL | FAIL |
| 80 nm weighted 4/6 (pairwise) | PASS | PASS | FAIL |
| 80 nm adaptive 4/6 (pairwise) | PASS | PASS | FAIL |

### Artifacts

- [raw.csv](raw.csv), [history.csv](history.csv), [impacts.csv](impacts.csv)
  contain the pilot data, including actual launch positions, current
  weights, original matched-Laplace impacts and flight times.
- [refinement/raw.csv](refinement/raw.csv),
  [refinement/history.csv](refinement/history.csv),
  [refinement/impacts.csv](refinement/impacts.csv) contain the six new
  independently refined solutions.
- [transitions.csv](transitions.csv) contains adjacent pilot group
  comparisons; [acceptance-transitions.csv](acceptance-transitions.csv)
  includes all coarse/fine gate transitions from both experiments;
  [acceptance.csv](acceptance.csv) records the separate statuses.
- [summary.json](summary.json), [refinement/summary.json](refinement/summary.json)
  record achieved coverage; [manifest.json](manifest.json),
  [refinement/manifest.json](refinement/manifest.json) identify the
  solver/source-input fingerprint.

## Conclusion

The new strategies address a specific source discretization error
identified by EV-07H: assigning integrated current to geometric panel
midpoints. The weighted and adaptive sources meet the 5 nm selected
meridional group convergence criterion on 6/8/12 groups; the adaptive
eight-group mesh study also passes. At 80 nm the adaptive centroid
becomes far less sensitive to group count, but covariance does not yet
meet its tolerance. The angular-group study also still fails: exact
reproduction of angular flux moments at all 24 surface azimuth samples
does not certify their own surface-mesh convergence.

**EV-07J** should independently and jointly refine angular surface
sampling, trajectory angular grouping (including unmerged samples),
meridional groups and harmonic source density, with a higher-resolution
control of the weak-emitting tails and full covariance. Repeat the
long-gap tests beyond six groups, evaluate launch-model sensitivities
and run the cross-law/cross-gap matrix before declaring convergence
for emitter arrays. The current experiment supports this direction
but does not establish a continuum or measured optical accuracy.
