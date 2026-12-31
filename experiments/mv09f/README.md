# MV-09F · How many reference voltages does interval selection need?

## Question

[MV-09E](../mv09e/README.md) qualified a single branch over a voltage
interval at a substantial up-front cost. Can fewer sampled voltages
recover the same choices, and what can they miss between samples?

## Data and assumptions

The six series, geometries, uniform work functions, voltage calibration
and budgets are those of [MV-09E](../../viz/mv09e_sweep.py). ER denotes
energy-resolved emission. Every sampled voltage includes curved MG and
ER, each paired with Laplace and self-consistent Poisson. Both meshes
(N = 32, G = 6 and N = 48, G = 8) use the same voltages. All earlier
models remain available. Neither the material table nor the production
shortcut lists change.

We reuse the [original integer grid](../mv09e/stencils.csv). At Vⱼ = V₀ exp(jh)
the conductance estimate uses currents at j ± 1 and j ± 2, with a
Richardson correction as in MV-09E. Current and anode RMS require j itself.
The cost of a plan is the **union** of these five-point stencils.

The [new calculations](midpoints.csv) add four validation centers at
j = −1.5, −0.5, 0.5 and 1.5. Their derivative stencils use eight half-integer
voltages from −3.5 to 3.5. No integer-grid current is reused for these
derivatives. The centers are twice as dense, while the differentiation step
h stays fixed. The added 192 paired runs bring the dense comparison to 408
pairs. The new data are independent voltage samples on the same six shapes
and the same physical solver. They are not independent device validation.

## Decisions and scoring

The [runner](../../viz/mv09f_sweep.py) can execute a sparse plan directly.
Each plan sees only its own voltage support. The [policy](../../viz/mv09f_policy.py)
uses the original [MV-09E screen](../../viz/mv09e_policy.py). For current,
conductance and beam RMS separately, it charges the magnitudes of law and
vacuum errors, their product and a reserve for observed numerical sensitivity.
It selects a single branch in the inherited priority order. An excessive
reference reserve returns an unresolved result. MV-09E retains its own
pilot and verification sequence for comparison.

The [audit](../../viz/mv09f_report.py) checks excluded centers after selection.
A screen miss includes failure of the approximation or numerical reserve
test. A direct miss means the absolute relative discrepancy against ER +
Poisson actually exceeds a limit on at least one mesh. For conductance the
comparison uses Richardson estimates on both branches. The dense row uses
all centers and has no withheld test. Only the half-integer centers have
fully disjoint derivative inputs. Other omitted centers may share currents.

## Results

The current limits range from 5% to 15%. Conductance and RMS limits are
5% and 2%. For the [sensitivity sweep](stress.csv), we also vary just the
conductance limit from 1% to 15% in 0.25 percentage point steps. This
gives 342 decisions per plan on the same data. Three are unresolved in
every plan (Cu at 1%, Ni at 1% and 1.25%). The sensitivity counts below
refer to the remaining 339 decisions. They are correlated tests, not
estimated failure probabilities.

| Centers used | Voltages | ER + P solves | Default screen misses / 6 | Sensitivity screen misses | Sensitivity direct misses |
|---|---:|---:|---:|---:|---:|
| Lower endpoint | 5 | 10 | 1 | 84 | 36 |
| Center | 5 | 10 | 1 | 31 | 27 |
| Upper endpoint | 5 | 10 | 0 | 1 | 0 |
| Center and upper endpoint | 7 | 14 | 0 | 0 | 0 |
| Both endpoints | 9 | 18 | 0 | 0 | 0 |
| Both endpoints and center | 9 | 18 | 0 | 0 | 0 |
| MV-09E, five centers | 9 | 18 | 0 | 0 | 0 |
| Dense, nine centers | 17 | 34 | — | — | — |

The reference counts include both meshes per series. The total number of
paired calculations is twice the reference count because curved MG is
evaluated separately. No default plan produced a direct miss.

![Cu conductance screen and reference solve counts](sampling.png)

For Cu the center accepts ER + Laplace. Its conductance score is 4.63%
there, rises above 5% at the new j = 1.5 midpoint and reaches 5.35% at
the upper endpoint. The largest direct discrepancy is 4.10%. The reserve
changes the decision.

For W_Li at an 11% conductance limit, the upper endpoint accepts curved
MG + Poisson with a 10.980% score. The lower endpoint reaches 11.055%.
The direct error stays below 11%. Including the center detects the
problem before the withheld test. Thus even the upper end is not always
the most restrictive point.

The center plus upper endpoint was the least expensive tested plan with
no misses across the sensitivity sweep. It reproduces the six default
MV-09E choices, ER + Laplace for Pt and Ni and ER + Poisson for the other
four. It reduces reference solves from 18 to 14 (22.2%). Both endpoints
alone cost as much as the five-center MV-09E study.

## Cost and reuse

[Comparison](comparison.csv) reports the sum of measured pair times over
the support, including one model setup per mesh. This reconstructs the
cost from the original timings for the integer-grid policies. For the
dense baseline, count only the original setup per mesh. The sum over six
series falls from 1072 s for MV-09E to 836 s for center plus upper
endpoint. These are accumulated per-series times from concurrent runs.
They exclude voltage calibration, postprocessing, compilation and file I/O.
The upper-endpoint plan also has a [fresh sparse run](high/runs.csv)
with 120 pairs. The audit checks its choices and scores against the original
data. For that plan the break-even estimate uses the fresh measurement.

The [benchmark](benchmark.csv) alternates two fresh forced calls at each of
the original nine voltages for each case, giving 108 current-only timings.
For a passing shortcut let Q be the qualification cost, P the time of a
reference sweep and L the time of the chosen sweep. The first number of
additional sweeps covering the cost is ceil(Q / (P − L)) if P > L.
The field stays blank for rejected proposals or when no time is saved.

| Series | Center + high Q (s) | ER + P (s) | ER + Laplace (s) | Break-even sweeps | MV-09E break-even |
|---|---:|---:|---:|---:|---:|
| Pt | 106.20 | 33.04 | 15.80 | 7 | 8 |
| Ni | 99.45 | 31.97 | 16.10 | 7 | 8 |

These are single-run estimates with six workers, not performance guarantees.
They assume comparable future current computations for which the same
qualification remains valid and stored currents cannot be reused. For an
identical request, reuse the archived values. The estimate excludes optics
recalculation. A full reference choice cannot recover qualification time
through a cheaper solver.

## Reproduction

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv09f
bash scripts/experiment.sh mv09f --campaign sparse --plan center_high --workers 6
bash scripts/experiment.sh mv09f --campaign all --workers 6
```

The default checks the archives and rebuilds [scores](dense.csv),
[summary](summary.json), tables and plot under `build/mv09f/archive-report`.
The sparse command defaults to `center_high` and runs without reading
midpoint validation results. Its proposed choices have no independent
audit in that run. Use `--help` for all plans. The last command reruns the
midpoints, timings and high-end repeat using the published MV-09E base
grid. Both live modes use the existing native ring kernel and require
a C compiler. [Tests](../../tests/test_mv09f.py) check evidence isolation,
residuals, replay, threshold failures and cost accounting.
