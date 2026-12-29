# EV-07K · Moment-aware meridional source quadrature

## Problem definition

[EV-07I](../ev07i/README.md) preserved cap current and its first
meridional moment by launching one weighted representative per block.
[EV-07J](../ev07j/README.md) found that low-current peripheral groups
contribute disproportionately to the anode covariance. At 5 nm the
joint 4→6 refinement failed the 2% covariance criterion even with
unmerged angular cells. First-moment preservation alone loses
within-block variance.

## Goal

At equal *total represented meridional trajectory nodes per angular
sector*, compare EV-07I adaptive first-moment nodes with a two-node
positive Gaussian rule, then separately test an optical-leverage
monitor. Retain the three emission laws, original BEM/Fourier-Poisson
solver, previous stationary data and independent optical gates.

## Short theory

A cap panel/sector contributes integrated current I_ik = J_ik dS_ik.
Apply the original conservative angular assignment a_kj. Within each
contiguous meridional block and angular group j, let q_i = sum_k a_kj I_ik.
Define total Q=sum_i q_i and the positive normalized measure w_i=q_i/Q
on panel centers s_i. Map the block support [s_min,s_max] linearly to
t in [0,1]. For nondegenerate variance v, construct the Jacobi matrix

    mu = sum_i w_i t_i,
    v  = sum_i w_i (t_i - mu)^2,
    a1 = sum_i w_i t_i (t_i - mu)^2 / v,
    H  = [[mu, sqrt(v)], [sqrt(v), a1]].

Its ordered eigenvalues are the two Gaussian nodes, and the squared
first components of the normalized eigenvectors give positive
quadrature weights, multiplied by Q. Undo the coordinate scaling.
The resulting rule integrates the discrete measure through degree
three: total current and first, second and third meridional moments
agree to roundoff. For an exactly/near-degenerate measure the two
coincident nodes split the weight; zero flux uses a finite midpoint
and zero weights. Each sector's moment residual is normalized by its
total current and powers of the full cap arc, with a roundoff guard.
No inference of exact impact covariance follows: the trajectory
map is nonlinear in launch position and space charge.

EV-07K-A uses the EV-07I current/current-density monitor, but each
block has TWO nodes, so G nodes means G/2 blocks. In EV-07K-B trace the
vacuum source at every original meridional panel with the inherited
angular group count. Let x_ij be its anode impact, mu_v the full
vacuum flux-weighted centroid, and define the per-panel optical
leverage L_i=sum_j q_ij |x_ij-mu_v|^2. The normalized monitor is

    monitor_i = 0.20 / n + 0.40 * F_i / sum(F) + 0.40 * L_i / sum(L)

with F_i=sum_j q_ij; zero components use the uniform distribution.
These are numerical design weights, not fitted material parameters.
Approximately equidistribute the monitor with contiguous nonempty
blocks. The vacuum-only partition is frozen throughout the charged
iteration; within every block recalculate the current measure and
Gaussian nodes/weights from the current charged emission.

Both nodes use the same flux-weighted angular coordinate of the
angular block (as in EV-07I). This does not resolve meridional-angle
correlation or angular quadrature bias. The cap position, normal and
work-function interpolation remain EV-07I's. The inherited fixed-path
solution provides only the warm start; the actual moving solver updates
flux, residence charges I*dt/e, trajectory positions, flight time and
launch nodes until stationary.

## Experiment description

The synthetic tungsten maps and material parameters are unchanged
from [EV-07G](../ev07g/README.md); see its work-function provenance.
No new physical or material parameter is introduced. Use WKB/Kemble
energy-resolved emission for the pilot, the same EV-06 operating points
and EV-07I controls: 32 meridional surface panels, K=24 azimuth
samples, A=12 trajectory angular groups, M=6 charge harmonics,
12 time nodes, 0.12 nm softening, 0.16 nm launch offset, 0.16 scaled
max time step and 2e-4 stationarity tolerance.

- 5 nm opposing pair: G=4,6,8 nodes per sector with both moment
  strategies; reuse matching EV-07I results at the same G.
- Targeted refinement: G=12 with both strategies, same controls.
- 80 nm single patch: G=6, moment-only, matched old adaptive
  reference. This is an equal-budget method comparison, NOT a
  three-level convergence study for the new long-gap method.
- Optional full campaign covers both gaps, both maps, all three laws,
  G=4/6/8/12 and both moment methods (96 configurations).

The comparison fixes the node budget G*A, not number of blocks
or elapsed runtime. The leverage rule has additional vacuum guide
overhead. Use EV-07H stationarity and current/charge/optics thresholds,
including the 2% full-covariance criterion. Independent three-level
study requires a passing fine transition and earlier pass or contraction.
Cross-method comparisons are diagnostic differences, not errors
relative to an exact solution.

## Implementation

- [Two-node source and stationary model](../../viz/ev07k.py)
  extends EV-07I without changing the existing solver.
- [EV-07I](../../viz/ev07i.py), [EV-07G](../../viz/ev07g.py) and
  [EV-07J](../../viz/ev07j.py) supply model, residual/reference
  validation and archived impact data.
- [Targeted refinement](../../scripts/ev07k_refinement.py) and
  [report](../../scripts/ev07k_report.py) preserve actual raw/impact/
  history records, independent transitions, acceptance and same-budget
  comparisons. Run records checkpoint atomically; the fingerprint
  covers source code and archived prior CSVs.
- [Tests](../../test/test_ev07k.py) validate positive support,
  discrete moments including skewed/degenerate measures, symmetry,
  leverage translation invariance, reconstructed charge and angular
  moments, archive consistency, and the accompanying MV audit.

```bash
EV07K_WORKERS=4 bash scripts/experiment.sh ev07k
OPENBLAS_NUM_THREADS=1 python3 scripts/ev07k_refinement.py --workers 2
python3 scripts/ev07k_report.py build/ev07k-pilot --refinement build/ev07k-refinement
OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s test -p 'test_ev07k.py' -v
# Expensive full matrix, not executed here:
EV07K_CAMPAIGN=full EV07K_WORKERS=4 bash scripts/experiment.sh ev07k
```

Re-run the same command to resume; use a new output directory if the
fingerprint differs. The report's same-budget differences use the
new moment solution as the denominator, not as ground truth.

## Assumptions and compromises

- Positive Gaussian quadrature integrates *discrete* source arc
  moments, not the exact continuum distribution or trajectory-map
  covariance. Within-sector angular correlation is still omitted.
- The guide uses vacuum trajectories, not a repeatedly re-partitioned
  charged solution. Its angular grouping is unchanged. For stronger
  redistribution the monitor may become less representative.
- Each block's two nodes are sorted by arc coordinate; the continuous
  labels are retained across nonlinear iterations. The warm-start
  uses the fixed vacuum paths with varying Gaussian weights only
  before the charged moving iteration.
- The physical source regularization, classical launch, missing
  near-surface transport and cap-only charge remain as before.
  A converged moment-preserving source is not a microscopic reference.
- In the inherited tail CSV, outermost_group selects only the final
  *node row* (G-1), not the entirety of the last two-node block.
  Fixed-s cutoff diagnostics classify representative nodes only.
- No Fortran port, new experimental measurement or full cross-law
  certification is claimed.

## Results

### Equal-budget 5 nm opposing-patch pilot

| G | Adaptive EV-07I RMS (nm) | EV-07K-A RMS (nm) | EV-07K-B RMS (nm) |
|---:|---:|---:|---:|
| 4 | 6.603903 | 6.835144 | 6.846620 |
| 6 | 6.697312 | 6.860689 | 6.867841 |
| 8 | 6.778280 | 6.868548 | 6.877315 |

| Method | 4→6 covariance change (%) | 6→8 covariance change (%) |
|---|---:|---:|
| EV-07I adaptive | 2.73203 | 2.32956 |
| EV-07K-A | 0.73215 | 0.22542 |
| EV-07K-B | 0.60466 | 0.27946 |

Both two-node strategies pass all current/charge/optics transition
tests on 4/6/8. The older variant fails the covariance criterion.
This compares equal represented node counts; the new method
improves stability but changes the optical result. The finer controls
below test the remaining group-count sensitivity.

### Twelve-node refinement

| Method | Current (µA) | Expected electrons | RMS spot radius (nm) |
|---|---:|---:|---:|
| EV-07I adaptive | 20.118206 | 0.391876 | 6.819296 |
| EV-07K-A | 20.117346 | 0.392620 | 6.874246 |
| EV-07K-B | 20.118578 | 0.392567 | 6.880699 |

For 8→12 the covariance changes are 1.17832%, 0.16974% and 0.09662%
respectively. Both new methods pass the 6/8/12 study and the 4/6/8
study; the old method passes only 6/8/12. At twelve nodes the
two new RMS radii differ by about 0.094%, while the new radii are
around 0.8–0.9% larger than the old result. This supports a more
stable meridional quadrature, not a fully ungrouped continuum
reference. A=12 still has the angular compression diagnosed by
EV-07J. No change is made to that control in this experiment.

![Equal-budget moment quadrature](moment-convergence.png)

### Long-gap equal-budget check (80 nm single patch)

| Method | G | Current (µA) | Expected electrons | Centroid x (nm) | RMS radius (nm) |
|---|---:|---:|---:|---:|---:|
| EV-07I adaptive | 6 | 9.866328 | 1.705479 | 14.340623 | 67.593220 |
| EV-07K-A | 6 | 9.866413 | 1.710483 | 14.367112 | 68.472061 |
| EV-07J adaptive (finer reference) | 12 | 9.866209 | 1.709162 | 14.359463 | 68.239072 |

Relative to the six-node old method, the two-node rule changes the
covariance by 2.55174% (new denominator), whereas current changes
by only 0.000858% and charge by 0.29255%. That is NOT an optical
pass for the same-budget substitution. Against the finer archived
EV-07J twelve-node adaptive control (same mesh/angular/harmonic
parameters), covariance changes by 0.68501%, current 0.00206%,
charge 0.07723%, and centroid by 0.007649 nm. All pairwise gates
pass in that comparison, which is promising but does not prove that
either model is the continuum reference. A three-level moment-rule
study and leverage variant at 80 nm are still pending.

### Coverage

All seven new pilot and both new twelve-node refinement solutions are
stationary and valid, i.e. nine new WKB configurations. Five unique
matching EV-07I adaptive controls are reused (one common control also
appears in the refinement file). Checkpoint fingerprints and archive
consistency tests are recorded. The six short-gap studies include
both old and new methods; five pass and the old 4/6/8 study fails.
All four studies for the new strategies pass; the 80 nm gate is
incomplete by design. The 96-configuration full campaign was not run.

## Conclusion

The new positive two-node rule preserves the discrete meridional
current moments with near-roundoff residuals and greatly decreases
the sensitivity of the computed optical covariance to node count
at equal trajectory budgets. The vacuum-leverage monitor gives the
smallest 8→12 covariance change in this pilot. The improvement is
not an assertion of physical or experimental accuracy: the long-gap
moment refinement, coupled unmerged angular/meridional source
study, launch/regularization sensitivity and all-law matrix are open.
The separate [MV series audit](../mv-audit/README.md) revises the
model-validity tasks and demonstrates how to reuse the EV references
without duplicating experiments.
