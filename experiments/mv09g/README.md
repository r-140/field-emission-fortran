# MV-09G · Does the two-center rule transfer to wider voltage intervals?

## Question

[MV-09F](../mv09f/README.md) found that testing the center and upper endpoint
was sufficient on its six intervals. Here we freeze that rule, change
the geometry and widen the sweeps. Does a pair accepted at those two
locations still pass elsewhere? Does its standard-grid prediction meet
the requested accuracy against a separately refined numerical reference?

## Design

The [cases](../../viz/mv09g_sweep.py) use uniform work functions from
[MV-09D](../../viz/mv09d_design.py), H/R = 400 and fixed vacuum voltage.
W_Li denotes the 4.50 eV EV-03 reference assumption. The other material
labels also change only the work function. The new geometries differ
from both the MV-09D holdout and MV-09E intervals.

| Series | Radius (nm) | Gap (nm) | Nominal center field (V/nm) | Current budget |
|---|---:|---:|---:|---:|
| long_W_Li | 5.90 | 38.5 | 8.36 | 15% |
| short_Ni | 3.45 | 12.5 | 7.78 | 10% |
| long_Cu | 4.95 | 31.5 | 7.88 | 15% |
| short_Mo | 3.15 | 11.5 | 8.32 | 5% |

The empty first ring at 32 panels determines V₀. All resolutions see
the same physical bias at matching centers. We take Vⱼ = V₀ exp(jh)
for h = 0.012, j = −4,…,4. The end-to-end ratio is exp(0.096) ≈ 1.101.
The largest prior log span was 0.040. The extra voltage points outside
the reported interval support differentiation.

The frozen [rule](../../viz/mv09f_policy.py) uses the [MV-09E screen](../../viz/mv09e_policy.py)
on current I, differential conductance G and flux-weighted anode RMS radius.
It keeps the error reserves and branch priority unchanged. The primary
limits for G and RMS are 5% and 2%. The choice remains fixed over the
whole interval. For comparison, we also select at the center alone, at
the upper endpoint alone, and at all nine centers.

Only j = 0 and 4 enter the primary decision. Each derivative needs currents
at j ± 1 and j ± 2. Thus two five-point stencils now share one voltage.
The pilot requires nine voltages and 18 ER + Poisson solves per interval
across the two meshes. Screening all nine centers requires 13 voltages
and 26 ER + Poisson solves. Both counts double for the full paired study
including curved Murphy–Good (MG). The seven omitted centers are withheld
from the decision, though derivative inputs overlap. We count the actual
union of stencils rather than reusing the 14-solve count for MV-09F.

## Numerical checks

[Paired calculations](stencils.csv) use curved MG and energy-resolved (ER)
emission with Laplace and independently closed Poisson branches. Each
[third-grid calculation](controls.csv) uses ER only. The latter data
do not enter the selector.

| Control | Standard | Fine | Third grid |
|---|---:|---:|---:|
| Cap panels | 32 | 48 | 64 |
| Adaptive groups | 6 | 8 | 10 |
| Segments | 12 | 12 | 16 |
| Closure tolerance | 2e−5 | 2e−5 | 5e−6 |
| Trajectory relative tolerance | 1e−7 | 1e−7 | 3e−8 |
| Maximum step | 0.12 | 0.12 | 0.08 |
| Log-voltage derivative step | 0.012 | 0.012 | 0.006 |

For each branch we use D(h) = (Iⱼ₊₁ − Iⱼ₋₁)/(2 h Vⱼ) and
G = (4 D(h) − D(2h))/3. The third grid uses index 2j at the same voltage.
There are 208 paired solves on the original two meshes and 84 on the
third, including all derivative neighbors. Stronger controls change
together, so this is a sensitivity test. It does not isolate a convergence
order or exclude systematic errors shared by the solver.

The [audit](../../viz/mv09g_report.py) separates three outcomes.

- A **screen miss** occurs if an omitted center violates the two-mesh
  criterion including reserves for the chosen branch or the reference.
- A **third-grid failure** occurs if the standard-grid selected observable
  differs from third-grid ER + Poisson by more than its tolerance at any
  reported center, including either pilot center.
- An **unresolved** choice means that even the two-mesh ER + Poisson
  reserve failed at a sampled center. No current is claimed for that choice.

The [interval table](intervals.csv) includes peak locations and how much
the sampled maximum underestimated each full-interval maximum. The
[diagnostics](diagnostics.csv) retain signed relative errors for all four
candidate branches. The relative current suppression by space charge is
1 − I(ER, Poisson) / I(ER, Laplace) at the same bias on the third grid.

## Results

![Suppression and signed conductance error](transfer.png)

At the default budgets all four two-center choices agree with the
nine-center decision. The table shows the largest absolute relative
discrepancies against third-grid ER + Poisson across all nine voltages.

| Series | Voltage range (V) | Suppression | Selected pair | I error | G error | RMS error |
|---|---:|---:|---|---:|---:|---:|
| W_Li | 54.36–59.84 | 6.536–12.984% | ER + Poisson | 0.879% | 0.846% | 0.036% |
| Ni | 24.95–27.47 | 0.063–0.239% | ER + Laplace | 0.367% | 0.340% | 0.065% |
| Cu | 42.70–47.00 | 1.730–4.299% | ER + Poisson | 0.752% | 0.764% | 0.027% |
| Mo | 24.42–26.88 | 1.139–2.989% | ER + Poisson | 0.431% | 0.443% | 0.026% |

For W_Li and Ni the largest absolute conductance discrepancies occur at
the omitted lower endpoint. The two samples underestimate these maxima
by 0.043 and 0.094 percentage points respectively. At Mo, using only
the center would accept ER + Laplace. Its upper-end conductance screen
reaches 6.63% including reserves, with a direct discrepancy of 4.96%.

### Sensitivity to the conductance budget

The [sensitivity sweep](sensitivity.csv) reuses the 57 MV-09F limits
from 1% through 15% in 0.25 percentage point increments. Each strategy
gives 228 correlated decisions, not 228 independent geometries. Misses
and third-grid failures can overlap. Unresolved decisions are excluded
from both counts.

| Plan | ER + P solves per series | Unresolved | Screen misses | Third-grid failures |
|---|---:|---:|---:|---:|
| Center | 10 | 8 | 23 | 3 |
| High end | 10 | 6 | 6 | 0 |
| Center and high end | 18 | 8 | 4 | 0 |
| Both ends, exploratory | 20 | 10 | 0 | 0 |
| All nine | 26 | 10 | — | 0 |

All four misses of the frozen plan include the low end. With an 11%
conductance budget, W_Li accepts curved MG + Poisson where the dense
screen retains ER + Poisson. With 2.25%, Ni accepts ER + Laplace where
the dense screen requires Poisson. For Ni at 2% and Mo at 1.25%, the
dense reference itself has insufficient margin.

After observing the low-end misses, we replayed the existing MV-09F
both-endpoints plan on these same data. The decisions matched the dense
screen throughout. It uses ten distinct voltages for a total of 20 ER
+ Poisson solves, two more than the frozen plan. This comparison is
exploratory. A new geometry sample is needed before recommending either
strategy generally. No public selector or eligibility list changed.

## Reproduction

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv09g
bash scripts/experiment.sh mv09g --campaign pilot --workers 6
bash scripts/experiment.sh mv09g --campaign all --workers 6
```

The default audits the archives, writes [summary](summary.json), tables
and plot to `build/mv09g/archive-report` and needs no live solver. The
pilot computes only the two-center proposal and has no independent check.
The full campaign calculates all three grids under `build/mv09g`. Live
modes require a C compiler and the project Python environment. The
[tests](../../tests/test_mv09g.py) check support isolation, controls,
disjoint geometries, missed extrema and invalid data.
