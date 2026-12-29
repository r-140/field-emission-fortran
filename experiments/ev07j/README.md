# EV-07J · Coupled angular and meridional source convergence

## Problem definition

[EV-07I](../ev07i/README.md) replaced geometric midpoint launch
representatives with conservative current-weighted and adaptive nodes.
The 5 nm opposing-patch test passed the meridional 6/8/12-group and
24/32/48-panel studies, but at fixed angular grouping. In particular,
grouping 24 angular surface cells into 12 trajectories per meridional
block altered the second angular flux moment. The 80 nm single-patch
case still failed the 2% footprint covariance criterion at 4/6 groups.

## Goal

Separate the effects of surface azimuth sampling K, trajectory angular
groups A, meridional groups G, and retained charge harmonics M, then
provide a coupled refinement path. Test the contribution of the
low-current outer source to the full electron-footprint covariance.
Preserve all previous experiments, three emission laws, the EV-07I
adaptive source and the EV-07G stationary Fourier-Poisson kernel.

## Short theory

A current-weighted launch group represents an integrated cap current
I_g = sum(J_ik dS_ik a_kg), where a_kg are conservative angular
assignment fractions. The discrete azimuthal flux moment of order m is

    f_m = |sum_g I_g exp(i m alpha_g)| / sum_g I_g.

When A=K, every angular surface cell is its own trajectory sector;
there is no angular merging and all discrete angular moments agree
with the underlying surface flux (apart from roundoff). Meridional
compression remains. The symmetry solver still evaluates equivalent
rotated/mirrored trajectories analytically, without changing their
weights or losing independently represented angular sectors.

Increasing K tests the surface integration resolution (including the
derived adaptive partition and boundary-map calibration). Increasing A
at fixed K tests the angular source representation. Increasing M is
not purely a numerical quadrature control: for the EV-07G regularized
three-dimensional charge source, the Fejer coefficient of harmonic m
is multiplied by 1 - |m|/(M+1). Thus increasing M changes both the
bandwidth and the smoothing of the represented azimuthal density.
The finite synthetic work-function map has modes <= 6, already
represented at M=6; the nonlinear current/beam density need not be
band-limited to these patch harmonics.

At the anode let x_g be each trajectory's 2D impact coordinate and
w_g = I_g / sum(I_g). Its full-beam centroid and covariance are

    mu = sum_g w_g x_g,
    C  = sum_g w_g (x_g - mu)(x_g - mu)^T,
    RMS radius = sqrt(trace(C)).

For a subset T of launch nodes, define its current fraction
F_T = sum_(g in T) w_g and its additive contribution

    C_T = sum_(g in T) w_g (x_g - mu)(x_g - mu)^T,
    L_T = trace(C_T) / trace(C).

The ratio L_T/F_T quantifies second-moment leverage. It can greatly
exceed one, even for a weak source, because the impact distance
enters quadratically. The centroid remains that of the *full* beam;
recentering the subset would not give an additive contribution.
This diagnostic is not a recomputed solution with the tail removed.

## Experiment description

The inherited synthetic tungsten reference (4.94 eV, 4.44–5.44 eV
comparison bounds) and contrast assumptions come from
[EV-07G](../ev07g/README.md); see its material provenance. No new
material constants or fit parameters are introduced. Terminal voltages
are again taken from the same EV-06 10 nA reference operating points,
not adjusted to match the total current of the new surface.

Pilot: energy-resolved WKB/Kemble law at 5 nm opposing patches, with
an 80 nm single-patch meridional study. The degrees of freedom are:

| Study | Gap (nm) | G | K | A | M |
|---|---:|---|---|---|---|
| Surface azimuth | 5 | 8 | 24/48/72 | 12 | 6 |
| Unmerged azimuth | 5 | 4 | 24/48/72 | 24/48/72 | 6 |
| Charge harmonics | 5 | 4 | 24 | 24 | 6/8/10 |
| Angular groups only | 5 | 4 | 72 | 12/24/72 | 6 |
| Long-gap groups | 80 | 6/8/12 | 24 | 12 | 6 |

The surface-azimuth and long-gap coarse points are directly reused
from EV-07I after validation. The other configurations are new. Shared
configurations are evaluated once. The lower meridional resolution
G=4 in the angular and harmonic studies is deliberately an economical
control: it isolates angular effects at fixed G and cannot certify
the jointly refined meridional/azimuthal continuum. All studies hold
the meridional surface mesh at 32, Gauss residence nodes at 12, Plummer
softening at 0.12 nm, launch offset at 0.16 nm, max scaled time step at
0.16 and stationary tolerance at 2e-4.

The full 168-configuration, 72-study campaign extends the same studies to 5/80 nm, both maps and
all three inherited laws, including groups 6/8/12 and the coupled
sequence (G,K,A,M) = (4,24,24,6), (6,48,48,8), (8,72,72,10).
Because M changes the Fejer model, this coupled sequence is assessed
as source sensitivity, not a pure numerical convergence proof.

The tests use the [EV-07H](../ev07h/README.md) thresholds: 1% current,
1% expected space charge, 0.10 percentage point suppression, 1%
centroid with 0.01 nm floor, 2% covariance relative Frobenius norm,
1% axis ratio, 5% RMS differential deflection with 0.001 nm floor
and 0.005 angular flux moment. A numerical three-level study requires
the finest transition to pass and the previous transition to pass
or contract. A source sensitivity requires both transitions to pass.

Tail fractions are calculated for fixed representative arc-coordinate
cuts s >= 3, 5 and 8 nm and the outermost meridional block. The cuts
are illustrative geometric diagnostics, not material parameters.
All moments are calculated from the actual stationary impact points.

A targeted coupled study at 5 nm runs the two finer joint controls from the
full plan using the pilot coarse reference. Its results are reported separately
from the independent pilot gates.

## Implementation

- [EV-07J campaign](../../viz/ev07j.py) uses the EV-07I WeightedModel
  directly with explicit K, A, G, M and complete per-run control keys.
- [EV-07I adaptive source](../../viz/ev07i.py) and
  [EV-07G transport](../../viz/ev07g.py) remain unchanged.
- The full tensor is independently reconstructed from individual
  weighted impact points. A missing point, mismatched key, invalid
  stationarity or missing history prevents a configuration from
  entering a convergence gate.
- Atomic individual JSON records in the build output support checkpoint
  and resume. CSV tables preserve physical controls, solver provenance,
  raw results, impacts, residual histories, acceptance transitions and
  tail fractions. The input fingerprint covers solver sources, the
  EV-06 operating points and archived EV-07I data.
- [Report script](../../scripts/ev07j_report.py) visualizes the actual
  run results; [tests](../../test/test_ev07j.py) verify independent
  controls, angular moment conservation, archival data and tail leverage.

From the repository root:

```bash
EV07J_WORKERS=4 bash scripts/experiment.sh ev07j
OPENBLAS_NUM_THREADS=1 python3 scripts/ev07j_coupled.py --workers 2
python3 scripts/ev07j_report.py build/ev07j-coupled --campaign coupled
OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s test -p 'test_ev07j.py' -v
# Expensive full matrix, not run as part of this pilot:
EV07J_CAMPAIGN=full EV07J_WORKERS=4 bash scripts/experiment.sh ev07j
```

Re-run the same command to resume. To retry invalid configurations,
use `viz/ev07j.py --retry-failed` with the same campaign/output
arguments. If the fingerprint differs, use a fresh output directory.
Archived records are reused only when all required physical/numerical
controls and their individual impact and history data match.

## Assumptions and compromises

- Classical grouped trajectories in a time-independent regularized
  Poisson field, cap-only transport and finite angular source harmonics
  are unchanged. This is not a kinetic/PIC simulation.
- Unmerged sectors remove angular grouping only; one current-weighted
  meridional representative still under-resolves within-block spread.
  The coarse G=4 angular studies do not bound coupled error.
- The low-current outermost block differs in physical extent as G
  changes; its trace fraction is a diagnostic of represented nodes,
  not a measurement of a common fixed physical tail or a proof that
  all emission from the original tail is resolved. Fixed s cuts also
  classify representatives, not unobserved within-block trajectories.
- Changing M changes the regularized source. Even a passing sensitivity
  gate does not imply the unsmoothed or microscopic limit.
- Launch offset/energy, regularization, finer meridional surface mesh,
  the full coupled cross-law matrix and measured microscopic maps
  remain separate validation requirements.

## Results

### Independent azimuth sampling at eight adaptive groups

| K | Current (µA) | Expected electrons | RMS spot radius (nm) | Grouped f2 | Surface f2 |
|---:|---:|---:|---:|---:|---:|
| 24 | 20.119271 | 0.391161 | 6.778280 | 0.152024 | 0.143130 |
| 48 | 20.119539 | 0.391160 | 6.778336 | 0.150001 | 0.143161 |
| 72 | 20.119460 | 0.391154 | 6.778199 | 0.149575 | 0.143116 |

All current, charge and optics gates pass with A=12. The 48→72
relative covariance change is 0.06168%, current 0.000393%, charge
0.001709%. The discrete surface angular flux moment is stable,
but compression to A=12 still gives an absolute f2 error 0.006459
at K=72. Refining K in isolation cannot eliminate this persistent
source-representation bias.

### Unmerged angular cells at four meridional groups

| K=A | Current (µA) | Expected electrons | RMS spot radius (nm) | f2 |
|---:|---:|---:|---:|---:|
| 24 | 20.118219 | 0.388343 | 6.604581 | 0.143287 |
| 48 | 20.118203 | 0.388342 | 6.604556 | 0.143281 |
| 72 | 20.118072 | 0.388335 | 6.604399 | 0.143230 |

Exact discrete surface-vs-group moment equality holds to rounding
error for every unmerged run (tests also cover the arbitrary
angular quadrature weights). The 48→72 covariance change is 0.01122%,
axis ratio change 0.00985%, and difference in f2 is 0.00005160.
All gates pass. This isolates the coupled K/A sampling at fixed
G=4; the RMS radii should not be compared directly to G=8 to infer
an isolated angular effect.

### Angular trajectory grouping at fixed K=72

| A | Current (µA) | Axis ratio | Grouped f2 | Surface f2 | Absolute f2 error |
|---:|---:|---:|---:|---:|---:|
| 12 | 20.117206 | 1.238713 | 0.149580 | 0.143116 | 0.006464 |
| 24 | 20.117878 | 1.229017 | 0.144641 | 0.143204 | 0.001436 |
| 72 | 20.118072 | 1.226269 | 0.143230 | 0.143230 | < 1e-14 |

The 12→24 change in f2 (0.004939) is just inside the 0.005
transition threshold. The 24→72 change (0.001411) and relative
covariance change (0.20984%) pass comfortably. Both the actual
change and the underlying angular moment bias matter; A=12
would not be a suitable discrete-flux reference at this control.

### Charge harmonic sensitivity

| M | Current (µA) | Expected electrons | RMS spot radius (nm) |
|---:|---:|---:|---:|
| 6 | 20.118219 | 0.388343 | 6.604581 |
| 8 | 20.116414 | 0.388303 | 6.604457 |
| 10 | 20.115271 | 0.388278 | 6.604380 |

At fixed K=A=24, G=4, both intervals pass the independent EV-07H
gates. Covariance changes 0.0303% and 0.0192%. The M=6 source is
relatively insensitive to this range of Fejer model changes at
this operating point; this conclusion need not hold for smaller
surface patch size, much higher beam current, or a long gap.

### Long-gap meridional refinement (80 nm single patch)

| G | Current (µA) | Expected electrons | Centroid x (nm) | RMS spot radius (nm) |
|---:|---:|---:|---:|---:|
| 6 | 9.866328 | 1.705479 | 14.340623 | 67.593220 |
| 8 | 9.866235 | 1.707243 | 14.349436 | 67.894698 |
| 12 | 9.866209 | 1.709162 | 14.359463 | 68.239072 |

| Transition | Current change (%) | Charge change (%) | Centroid delta (nm) | Covariance change (%) |
|---|---:|---:|---:|---:|
| 6→8 | 0.000943 | 0.103323 | 0.008813 | 0.885384 |
| 8→12 | 0.000264 | 0.112276 | 0.010027 | 1.006043 |

Both transitions meet the current, charge and optics thresholds.
The covariance changes do not contract monotonically, but both are
under 2%, which meets the declared three-level gate. The original
EV-07I 4→6 adaptive covariance change was 2.928%. This resolves
the earlier long-gap meridional test at fixed K=24, A=12, M=6;
it does not establish angular or harmonic convergence for 80 nm.

![Independent source convergence](source-convergence.png)

### Tail contributions

| Gap (nm) | G | Outermost group current (%) | Share of trace(C) (%) | Leverage |
|---:|---:|---:|---:|---:|
| 5 | 8 | 3.070 | 19.747 | 6.431 |
| 80 | 6 | 7.818 | 32.401 | 4.144 |
| 80 | 8 | 5.249 | 25.231 | 4.807 |
| 80 | 12 | 2.074 | 13.324 | 6.426 |

The outermost block retains a disproportionate contribution to optical
second moments, even at 12 meridional groups. The physical extent of
the block varies with G (the partitions are stored in raw.csv).
These are additive covariance contributions about the full centroid,
not dispersion of the subset. The fixed representative s cuts are
reported separately in tail.csv and should also be interpreted with
the caveat that the within-block shape is not resolved. A future
moment-aware source quadrature should preserve more than the first
meridional current moment, and should be tested at equal budgets.

![Peripheral current and covariance shares](tail-leverage.png)

### Coverage of the independent pilot

All 11 new configurations are stationary and valid. Two matching EV-07I
configurations are reused and labeled; 13/13 total configurations and
all five three-level acceptance studies pass. This does not certify
the joint refinement, for which a separate control is presented below.

### Coupled G/K/A/M control at 5 nm

The additional three-level control uses the validated coarse pilot
point and two new finer configurations, keeping the angular samples
unmerged at every level. The represented number of cap trajectories
increases from 96 to 288 to 576 (with symmetry-equivalent trajectories
computed through the inherited symmetry reduction). This costs much
more than changing a single control. Because M also changes smoothing,
we do not use contraction alone to pass this source-sensitivity gate.

| G/K/A/M | Current (µA) | Expected electrons | RMS spot radius (nm) |
|---|---:|---:|---:|
| 4/24/24/6 | 20.118219 | 0.388343 | 6.604581 |
| 6/48/48/8 | 20.119595 | 0.390299 | 6.732099 |
| 8/72/72/10 | 20.117487 | 0.391088 | 6.778287 |

| Transition | Current change (%) | Charge change (%) | Covariance change (%) | Optical gate |
|---|---:|---:|---:|---|
| 4→6 groups, joint | 0.006840 | 0.501095 | 3.700711 | Fail |
| 6→8 groups, joint | 0.010477 | 0.201791 | 1.336988 | Pass |

All three stationary solutions are valid. The fine optical transition
passes and the normalized error contracts, but the complete source
sensitivity **fails** by design: the first covariance change exceeds 2%.
Unlike a pure numerical three-level study, BOTH intervals must pass
for a changing Fejer model. This preserves the distinction between
fine pairwise numerical agreement and a validated range of source
models. The finer result's grouped angular f2 is 0.1428461 and its
axis ratio is 1.219650. The independently sampled G=8, K=72, A=12,
M=6 radius is very close (6.778199 nm), but its angular moment and
axis ratio are still biased; matching spot radius alone is inadequate.

![Coupled source convergence](coupled/source-convergence.png)

The complete pilot plus this targeted check contain 15 unique valid
stationary configurations (13 newly calculated, two archived EV-07I
controls). Five independent studies pass; the additional coupled
source-sensitivity study fails its optical criterion while current and
charge pass. All individual impact, residual and tail records are
available in the accompanying CSV files. The full 168-configuration
cross-law/cross-gap matrix was not run.

## Conclusion

The azimuth surface quadrature and unmerged angular trajectories
are highly stable at the studied 5 nm controls. The 80 nm meridional
6/8/12 study now passes at the inherited angular grouping. The joint
6→8 refinement gives a small enough optical change at the fine end,
but the 4→6 transition is still outside the gate. The large optical
leverage of the last, weakly emitting cap group is direct evidence
that first-moment-preserving launch representatives and current-only
refinement targets do not ensure accurate second moments.

A useful next step, **EV-07K**, is moment-aware meridional source
quadrature: compare first-moment nodes with positive multi-node
quadrature designed to preserve within-block variance, and a
vacuum-impact leverage-based partition monitor. Compare equal
trajectory budgets before increasing resolution and repeat the
coupled refinements. This does not substitute for the full three-law
matrix, launch/softening sensitivities or later measured microscopic
orientation and emission-area validation.
