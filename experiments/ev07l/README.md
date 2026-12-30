# EV-07L · Coupled convergence of moment-preserving source quadrature

## Problem definition

[EV-07K](../ev07k/README.md) replaced first-moment representatives with
positive two-node Gaussian rules through cubic degree in the cap arc
coordinate. This substantially improved the spot covariance under
meridional refinement at a fixed, compressed angular source (K=24,
A=12). It did **not** establish joint angular/meridional convergence:
the two nodes still shared one angular coordinate per angular group,
and a long-gap comparison used only one new resolution.

## Goal

Test the moment quadrature without merging angular sectors. Separate
the effects of meridional refinement, angular refinement and their
combination at identical physical source parameters. Also test a
long-gap three-level meridional series against the earlier adaptive
source. Retain all original emission models and source decorators.

## Short theory

The vacuum-field and stationary Fourier-Poisson boundary-value
problem is identical to EV-07G–K. At a given surface cell
I_ik = J_ik dS_ik. For each contiguous meridional block and angular
group, EV-07K preserves the current-weighted discrete arc moments
through degree three. Its two positive nodes preserve the source
current, but generally do not exactly integrate a nonlinear
trajectory map.

In the *unmerged* case A=K, every angular group corresponds to one
original angular sector. Consequently the represented discrete source
angular moments sum exactly to the original surface-cell angular
moments: the angular merging error vanishes. This is a property of the
**discrete** source; K must still be refined to test angular sampling,
and the finite harmonic order M still controls the electrostatic
density model.

For each stationary solution, independently evaluate the current I,
steady-flight charge Q = sum_j I_j t_j/e, anode centroid and
full covariance C = sum_j (I_j/sum I_j)(x_j-mu)(x_j-mu)^T.
The RMS spot radius is sqrt(tr C). Compare consecutive configurations
by the relative Frobenius norm ||C_coarse-C_fine||_F/||C_fine||_F.
A numerical study passes if its fine transition meets the separate
current, charge and optics thresholds from EV-07H, and its coarse
transition passes or the normalized score contracts. A pass at
fixed M and fixed physical regularization is not a proof of
convergence to the unregularized continuum problem.

## Experiment description

Use the inherited synthetic tungsten patch maps, the same material
and electrical parameters as [EV-07G](../ev07g/README.md), and the
same energy-resolved WKB/Kemble law for this pilot. The work function
and contact assumptions are inherited; no material parameter is
introduced. Use the fixed terminal-voltage operating points selected
by the EV-06 10 nA crossings, not a 10 nA current constraint on the
patch-covered emitter.

All studies hold the following controls fixed: surface meridional
mesh 32, M=6 Fourier charge harmonics, 12 time nodes, 0.12 nm softening,
0.16 nm launch offset, 0.16 scaled maximum time step and 2e-4
stationarity tolerance. G denotes total represented meridional nodes
per angular sector (G/2 two-node blocks), K the surface angular
samples, A the trajectory angular groups.

| Study | Gap/map | Coarse (G/K/A) | Middle | Fine |
|---|---|---|---|---|
| Meridian, unmerged | 5 nm pair | 4/24/24 | 6/24/24 | 8/24/24 |
| Azimuth, unmerged | 5 nm pair | 4/24/24 | 4/36/36 | 4/48/48 |
| Coupled, unmerged | 5 nm pair | 4/24/24 | 6/36/36 | 8/48/48 |
| Meridian, merged | 5 nm pair | 4/24/12 | 6/24/12 | 8/24/12 |
| Long gap, merged | 80 nm single | 4/24/12 | 6/24/12 | 8/24/12 |

The unmerged angular grid 24/36/48 is an economical pilot; the
72-sector grid used in EV-07J remains a finer control. Shared points
are computed once. The older weighted/adaptive and leverage variants
are retained as archived controls where the complete configuration
matches; an equal-mode comparison is not a reference error.

Optional `refinement` tests 6/36/36 → 8/48/48 → 12/72/72 at 5 nm and
G=6/8/12 at 80 nm with A=12. Optional `full` expands both moment
strategies, both gaps and both patch maps, and **all three inherited laws**
to the independent and coupled studies. Both optional campaigns are
computationally expensive and can be run separately; the pilot does
not certify them.

## Implementation

- [EV-07L driver](../../viz/ev07l.py) decorates EV-07K; no change to
  the transport or barrier calculation. Archives are joined by all
  controls, checked for stationary residuals and reconstructed
  footprint and residence charge, with explicit provenance.
- [EV-07K](../../viz/ev07k.py), [EV-07J](../../viz/ev07j.py), and
  [EV-07H](../../viz/ev07h.py) define source quadrature, earlier
  references and acceptance thresholds. No physics parameters were
  retuned to obtain acceptance.
- [Tests](../../test/test_ev07l.py) check independent controls,
  strict record identity, incomplete/invalid gate behavior,
  two-node peripheral-block covariance and saved pilot consistency.
- [Plotting](../../scripts/ev07l_report.py) uses the validated records
  rather than interpolating missing numerical results.

Output includes raw stationary rows, weighted impact/flight and
iteration histories, three-level studies, transitions, exact-control
comparisons, tail diagnostics, manifest and summary. The full
outermost two-node block now has its own additive covariance share,
distinct from the inherited single outermost node row. Missing or
invalid configurations cannot pass a three-level study.

```bash
EV07L_WORKERS=4 bash scripts/experiment.sh ev07l
OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s test -p 'test_ev07l.py' -v
# Optional, not included in the pilot:
EV07L_CAMPAIGN=refinement EV07L_WORKERS=4 bash scripts/experiment.sh ev07l
EV07L_CAMPAIGN=full EV07L_WORKERS=4 bash scripts/experiment.sh ev07l
```

Checkpoints are saved per configuration and resumed only with matching
source/archive fingerprint and campaign. An optional fresh
`--no-archive` run recomputes all target configurations (older control
records remain useful for comparison). Use a new output directory
when changing source or campaign; `--retry-failed` retries invalid
checkpoint records.

## Assumptions and compromises

- Only K=A removes angular **merging**; the finite angular-sampling
  error and M=6 charge density truncation are not removed.
- The selected pilot cases and WKB/Kemble law are not the complete
  domain, nor a validation of exact quantum transport or microscopic
  injection. No full independent mesh/launch/regularization matrix
  is claimed.
- The moment rule preserves source moments rather than exact anode
  covariance. Any remaining error must be measured, not inferred
  from the formal degree of the quadrature. Cap-only launch coverage,
  classical trajectories and the softening remain inherited.
- An archived or recomputed record must meet the solver checks before
  comparison. Convergence of one observable cannot certify another.

## Results

The input baseline was GitHub main commit
`ce79cf8440ab32580f07ab69a8621bccfaf11ea8`.
The archived controls have explicit provenance; new values are
actual stationary recalculations, not interpolated estimates.

### 5 nm opposing-patch pilot

| G | K | A | I (µA) | Q/e (electrons) | RMS radius (nm) |
|---:|---:|---:|---:|---:|---:|
| 4 | 24 | 24 | 20.117675 | 0.392410 | 6.835760 |
| 6 | 24 | 24 | 20.120599 | 0.392491 | 6.861134 |
| 8 | 24 | 24 | 20.120823 | 0.392510 | 6.868907 |
| 4 | 36 | 36 | 20.117526 | 0.392403 | 6.835602 |
| 6 | 36 | 36 | 20.120453 | 0.392483 | 6.860969 |
| 4 | 48 | 48 | 20.117660 | 0.392410 | 6.835743 |
| 8 | 48 | 48 | 20.120808 | 0.392510 | 6.868892 |

| Study | Covariance coarse → middle (%) | Covariance middle → fine (%) | Overall gate |
|---|---:|---:|---|
| Meridian, unmerged | 0.729325 | 0.222751 | pass |
| Azimuth, unmerged | 0.011818 | 0.010551 | pass |
| Coupled, unmerged | 0.723537 | 0.227960 | pass |
| Meridian, merged (EV-07K) | 0.732146 | 0.225416 | pass |

At the finest coupled transition the current change is 0.001761%,
the charge change is 0.006846%, and the covariance change is 0.227960%.
The full optics score (maximum normalized component, including
the other optical metrics) is 0.113980, below the threshold of 1.
All four 5 nm studies pass current, charge and optics. This is a
three-level comparison at fixed M; it is not an extrapolation or
formal order-of-accuracy estimate.

At G=8, K=24 the merged (A=12) and unmerged (A=24) moment variants
have almost identical RMS radii (6.868548 versus 6.868907 nm, about
0.0052% difference), but the covariance tensors differ by 1.345372%
and the normalized second angular moment differs by 0.008747,
exceeding the absolute angular-moment threshold 0.005. The complete
optics comparison therefore fails even though the radius and
covariance norms separately look acceptable. The two-node rule does
not repair angular merging; retaining A=K fixes this particular
discrete-moment loss to roundoff.

The old adaptive source at G=4, K=A=48 gives RMS radius about
6.6046 nm. Its covariance differs from the moment source by 6.56%
at the same budget. Neither low-resolution method is an independent
exact reference; the convergence evidence favors the moment source
in the tested regime.

At a fixed G=8, the direct pairwise K=A=24 versus K=A=48
comparison changes the covariance by only 0.001237%, the current by
0.0000751%, and the charge by 0.000179%. Thus G=8, K=A=24 is a
cost-effective *candidate* for this one operating point at M=6,
pending broader source/mesh sensitivity checks.

### 80 nm isolated-patch meridional study

| G | Adaptive RMS (nm), same controls | Moment RMS (nm) | I (µA), moment | Q/e (electrons), moment |
|---:|---:|---:|---:|---:|
| 4 | not archived | 68.434720 | 9.865763 | 1.710612 |
| 6 | 67.593220 | 68.472061 | 9.866413 | 1.710483 |
| 8 | 67.894698 | 68.476970 | 9.866288 | 1.710425 |

| Transition | Covariance change (%) | Current change (%) | Charge change (%) | Optics score |
|---|---:|---:|---:|---:|
| 4 → 6 | 0.124383 | 0.006586 | 0.007490 | 0.390868 |
| 6 → 8 | 0.032039 | 0.001265 | 0.003430 | 0.189521 |

At K=24, A=12 the three-level long-gap study is **pass**: current pass, charge pass, optics pass. This is a fixed-angular-group meridional check, not an unmerged angular or physical-source certification.

| G | Outermost two-node block: current share (%) | Outermost block: trace-covariance share (%) |
|---:|---:|---:|
| 4 | 38.006 | 75.618 |
| 6 | 21.822 | 58.742 |
| 8 | 15.875 | 49.908 |

The covariance share is evaluated around the full-beam centroid, not the centroid of the outer block. The boundaries of that block change with G, so its share is a resolution diagnostic rather than a fixed physical region.

![Independent and coupled convergence of the two-node moment source](source-convergence.png)

### Acceptance and limitations

The pilot contains 13 valid target configurations (9 recalculated, 4 verified EV-07K targets) and 10 independently validated earlier control records. Of the five study gates, 5 pass and 0 fail. See [studies](studies.csv), [transitions](transitions.csv), [exact-control comparisons](comparisons.csv), [raw](raw.csv), [impacts](impacts.csv), [history](history.csv), [tails](tail.csv), [summary](summary.json), and [manifest](manifest.json).

## Conclusion

At 5 nm and fixed source regularization/charge harmonics, EV-07K moment quadrature retains its improved meridional convergence when the angular grouping is removed. Independent angular and joint angle/meridian refinement pass. Choose G=8, K=A=24 as an economical candidate at this operating point, not a universal control.

The long-gap study separately tests resolution at fixed merged angles. Wider angular, G=12/K=72, Fourier-harmonic, physical injection, and all-law tests remain open. No extrapolation to a continuum reference, semiconductor source or other geometry is justified. The validated scalar current/charge comparisons are now appropriate inputs to a targeted MV-06 Laplace-versus-Poisson boundary study; optical certification remains separate.

The preceding Python/C reference solvers and all three emission laws are unchanged.
