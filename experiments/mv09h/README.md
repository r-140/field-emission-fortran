# MV-09H · Do both endpoints bound the interior error?

## Question

The exploratory endpoint test in [MV-09G](../mv09g/README.md) agreed with
the dense study on all four previous geometries. Here both endpoints are
fixed before the new runs. We ask whether a peak between them can change
the chosen model, and whether such a change matters for the observables.

## New intervals

The [design](../../viz/mv09h_sweep.py) retains H/R = 400, an axisymmetric
tip, uniform work functions from [MV-09D](../../viz/mv09d_design.py)
and the MV-09G log-voltage step h = 0.012. The four combinations of radius
and gap are absent from the MV-09D holdout and MV-09E/G interval sets.
Each interval receives one fixed model pair.

| Material | Radius (nm) | Gap (nm) | Nominal center field (V/nm) | Current tolerance |
|---|---:|---:|---:|---:|
| W | 5.65 | 36.5 | 8.33 | 15% |
| Cu | 4.70 | 23.5 | 7.95 | 10% |
| Mo | 3.55 | 15.5 | 7.84 | 5% |
| Pt | 4.15 | 14.5 | 8.72 | 10% |

Voltages are Vⱼ = V₀ exp(jh) from j = −4 through +4 at increments of 0.5.
V₀ is calibrated once per geometry on the empty first ring at 32 panels.
The same physical voltages are used across resolutions. The endpoint
ratio is exp(0.096), about 1.101. The conductance and anode RMS budgets
are 5% and 2% respectively.

## Separation of selection and validation

The [MV-09F selector](../../viz/mv09f_policy.py) receives just the requested
subset of [paired calculations](stencils.csv). At each selected center it
applies the [MV-09E criterion](../../viz/mv09e_policy.py) to total emitted
current I, differential conductance G and flux-weighted RMS impact radius.
The screen combines the magnitudes of law and vacuum errors and reserves
the observed mesh and derivative sensitivity. It does not credit opposing
errors. When the reference itself fails this screen, the choice is
unresolved. We retain the existing order of candidate pairs and eligibility
lists for earlier commands.

The primary policy samples j = −4 and +4. The inherited slope uses
D(h) = (Iⱼ₊₁ − Iⱼ₋₁)/(2 h Vⱼ) and G = (4 D(h) − D(2h))/3. Screening
one center therefore requires currents at five voltages. The outermost
neighbors serve differentiation only. The dense audit has 17 centers.
Of the 15 omitted centers, the eight half-integers are especially useful.
Their complete derivative stencils use only half-integer voltages and
share no currents with the endpoint, upper-end or center-plus-high tests.
Some integer validation stencils overlap the input data.

| Plan | Centers | Distinct voltages for two-mesh screening | ER + Poisson solves per interval |
|---|---:|---:|---:|
| Upper endpoint | 1 | 5 | 10 |
| Center and high endpoint | 2 | 9 | 18 |
| Both endpoints | 2 | 10 | 20 |
| Dense audit | 17 | 25 | 50 |

The full two-mesh archive contains 400 pairs. Each pair includes Laplace
and separately closed Poisson solutions at a fixed emission law. Both
curved Murphy–Good (MG) and energy-resolved (ER) emission are evaluated.
The [84 additional ER pairs](controls.csv) use the MV-09G third grid
with 64 panels, 10 adaptive groups, 16 segments, closure tolerance 5×10⁻⁶
and a halved differentiation step. At the third resolution, 21 voltages
suffice for all 17 slopes. These controls do not enter any model choice.
The reference shares the underlying solver and physical assumptions.

## How to interpret the audit

- A screen miss is a violation of the two-mesh criterion at an omitted
  center. The criterion includes numerical reserves. A miss can also
  indicate inadequate reference resolution.
- A third-grid failure occurs if the selected standard-grid prediction
  exceeds the requested relative tolerance against ER + Poisson on the
  third mesh at any reported center.
- A sampled interior excess is the positive part of the largest interior
  value minus the larger endpoint value. The [peak table](extrema.csv)
  applies this to each screen and to absolute relative discrepancies on
  both the standard and fine grids. We also check whether the other mesh
  exceeds both of its own endpoints at the very same voltage. The
  independent excess uses the eight
  half-integer probes only. A peak need not cause a tolerance violation.

The [sensitivity sweep](sensitivity.csv) varies only the conductance
limit from 1% to 15% in 0.25 percentage point increments. Each strategy
is tested on 228 combinations of geometry and budget. These are repeated
views of four numerical experiments. In addition, the [audit](../../viz/mv09h_report.py)
partitions the budget range at the exact maximum conductance scores of
each pair for the sampled and dense strategies. Each comparison is constant
from a threshold through the next threshold, excluding the right end.
This detects narrow [mismatch bands](mismatch_bands.csv) that can fall
between tested budgets. The sweep separately includes 15%. This reasoning
applies to the budgets on this discrete voltage grid only.
## Results

All four plans agree at the default budgets. The table shows the largest
absolute relative discrepancies between the selected standard-grid model
and the third-grid control across the 17 reported voltages. See the
[interval results](intervals.csv) and [pointwise values](diagnostics.csv).

| Material | Selected pair | Current | Conductance | RMS radius |
|---|---|---:|---:|---:|
| W | ER + Poisson | 0.8548% | 0.8387% | 0.0233% |
| Cu | ER + Poisson | 0.7118% | 0.7236% | 0.0327% |
| Mo | ER + Poisson | 0.4851% | 0.5007% | 0.0282% |
| Pt | ER + Laplace | 0.5419% | 0.5096% | 0.0678% |

![Conductance screen for ER with Laplace and signed discrepancies for selected models](endpoints.png)

In Mo the ER + Laplace conductance score crosses the 5% limit near the
upper end. Only Pt keeps that score below 5% throughout. The numerical
reserve matters at tighter tolerances. At a 2% conductance limit for Pt,
center plus high accepts ER + Poisson. The low endpoint requires about
2.173% even for this reference, so both endpoints and the dense audit
leave the interval unresolved.

| Plan | Unresolved / 228 | Different from dense | Screen misses | Third-grid failures among selections | Estimated work (s) |
|---|---:|---:|---:|---:|---:|
| Both endpoints | 10 | 0 | 0 | 0 | 782 |
| Center and high | 9 | 1 | 1 | 0 | 738 |
| Upper endpoint | 6 | 4 | 4 | 0 | 436 |
| Dense audit | 10 | 0 | 0 | 0 | 1935 |

The endpoint plan selects ER + Laplace 114 times, ER + Poisson 88 times
and curved MG + Poisson 16 times. Across the entire 1–15% conductance
budget range, the threshold analysis finds no mismatch band for this
plan. Center plus high has six bands across the four intervals. For
example, W switches too early to curved MG + Poisson between about
11.143% and 11.194%, which the 0.25-point sweep alone misses.

Both endpoints save 60% of the ER + Poisson solves compared with dense
qualification and add two such solves per interval compared with center
plus high. Estimated work sums measured pair times across all four
intervals and one mean setup per mesh and geometry. Runs shared eight
workers. These estimates exclude third-grid controls and do not measure
elapsed wall time. The same evidence supports all 57 budgets.

## Interpretation

The endpoints can miss genuine features of the sampled errors. For Cu
with ER + Poisson, the standard-grid conductance discrepancy reaches
0.72356% at 40.860 V, above the larger endpoint value of 0.72241%.
The excess disappears on the fine mesh. At 41.852 V the RMS discrepancy
exceeds both endpoints on both meshes, by just 0.000028 percentage
points on the standard mesh. Neither feature changes the default choice.

Both endpoints are a useful way to qualify the four tested intervals.
The agreement of decisions does not establish a continuous error bound
or a guarantee for other geometries, interval widths or work functions.
Keep the dense audit for new regimes and resolve inadequate reference
accuracy before accepting a model. The third mesh tests numerical
sensitivity within the same solver. Independent physical validation
remains open.

## Reproduction

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv09h
bash scripts/experiment.sh mv09h --campaign pilot --workers 6
bash scripts/experiment.sh mv09h --campaign all --workers 6
```

The default command verifies the archives and rebuilds the [summary](summary.json),
tables and figure in `build/mv09h/archive-report`. The pilot runs just the
endpoint proposal, including its derivative neighbors, on two meshes
and writes to `build/mv09h/pilot`. It cannot verify missed extrema on
its own. The full campaign recomputes all 484 paired runs under
`build/mv09h`. Live modes use a C compiler and the project Python
environment. The [tests](../../tests/test_mv09h.py) include a synthetic
interior peak, a narrow threshold band, isolation of the pilot inputs
and rejection of corrupt or missing controls.

All prior experiment commands and forced choices remain available,
including FN and planar MG through MV-09C. The public eligibility
lists are unchanged.
