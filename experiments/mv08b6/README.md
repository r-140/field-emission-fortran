# MV-08B.6 · Can a 5% Laplace current criterion transfer across tip conditions?

## Question

[MV-08B.5](../mv08b5/README.md) found an energy-resolved (ER) crossing near
5.1 nm for one work function, gap, nominal field and aspect ratio. Can that
radius dependence predict when it is safe to neglect space charge at other
conditions? A false acceptance means using Laplace when its total emitted
current differs from the same-law Poisson result by more than 5%.

## Controlled comparison

For each shape, [calibrate the voltage](../../viz/mv08b6.py) on the N = 32
vacuum mesh to match the first-ring field F. Reuse that voltage for both
solvers, all four laws and the repeats. H/R = 400, with the B.5 cap and
flank geometry. R is the apex radius, d the apex-to-anode distance.
Changing R also changes H. Matching F across shapes or gaps changes voltage.

| Block | R (nm) | d (nm) | Material inputs | F (V/nm) | Conditions |
|---|---|---|---|---|---:|
| Anchor | 4 | 20 | W_Li | 8 | 1 |
| Full factorial | 3, 6 | 10, 40 | W_Li, Pt | 7, 9 | 16 |
| Interior | 3.5, 5.5 | 15, 30 | W, Mo | 8 or 8.5 | 8 |
| Higher field | 3.5, 5.5 | 10, 40 | Pt | 12 | 4 |

For the interior block, count how many of R, d and φ are at their upper
level. Assign 8 V/nm for even parity, 8.5 V/nm otherwise. Use only the
full factorial block for matched single-factor comparisons. Every condition
has its own Fowler–Nordheim (FN), planar Murphy–Good (MG), curved MG and
ER Laplace and stationary Poisson calculations. No selection is enabled.

Uniform work functions come from [MV-06](../../viz/mv06_planar.py).
W_Li uses the [EV-03 assumption](../../viz/ev03_reference.py) of 4.50 eV.
W, Mo and Pt use 4.55, 4.60 and 5.65 eV, respectively, following
[the project material table](../../src/materials.f90) and Michaelson (1977),
[Table III](https://doi.org/10.1063/1.323539). Only φ changes between
materials. There are no facet, temperature or material-specific band changes.

## Prediction and scoring

The [reference calculation](../../viz/mv08b.py) iterates moving charge,
induced surface charge, emission and trajectories independently for each
law. The emitted current includes the small flank term. Only the cap feeds
the traced beam. The vacuum voltage is fixed with no circuit drop.
Let δ = I_L / I_P − 1. Accept Laplace for this observable if |δ| ≤ 0.05.

1. **Radius only.** Reuse the frozen [B.5 log-current interpolator](../../viz/mv08b5_report.py)
   for each law and solver at H/R = 400. Predict δ from the two interpolated
   currents, ignoring changes in d, F and φ. This deliberately tests the
   cost of transferring a rule outside its calibration conditions.
2. **One charge update.** Trace the empty-gap adaptive flux groups.
   Deposit the expected electron counts q = I_g Δt / e along each ray with
   Gauss–Legendre residence weights. Solve once for the induced electrode
   response, include the beam potential along the surface normals, and
   recompute emission I₁ with the same law. Test |I_L / I₁ − 1| ≤ 0.05.
   The probe runs before the reference solve and receives no converged beam.
3. **Guarded probe.** Use 4% for the same prediction. The reference
   criterion remains 5%. The one percentage point margin is a sensitivity
   test, without a statistical confidence interpretation.

[Scoring](../../viz/mv08b6_report.py) excludes the anchor and all numerical
repeats. A missing direct reference is unresolved. A failed probe abstains.
Neither counts as an acceptance. The archive report checks all eight anchor
branches against B.5 on current, collected flux, first-ring field, effective
area and RMS spot radius at relative tolerance 10⁻⁶.

## Results

All 116 base pairs resolved. Of the 112 new pairs, 78 met the 5% criterion
and 34 exceeded it. Within each law the comparison isolates the effect of
the vacuum solver. It cannot certify the emission law itself.

| Prediction | True accepts | False accepts | True rejects | False rejects |
|---|---:|---:|---:|---:|
| B.5 radius only | 52 | 4 | 30 | 26 |
| One charge update | 76 | 0 | 34 | 2 |
| Guarded probe | 70 | 0 | 34 | 8 |

![Predicted versus directly computed excess for 112 pairs](transfer.png)

At R = 3 nm, W_Li, F = 9 V/nm, the ER excess increases from 4.898% at
d = 10 nm to 7.135% at d = 40 nm. The transferred prediction is 1.992%
in both cases. The probe gives 5.149% and 7.667%, respectively. It rejects
the first case unnecessarily on the base mesh. The largest false acceptance
by radius alone occurs at the second condition with curved MG (8.167%).
Three of the four false acceptances involve curved MG, one involves ER.

The [matched contrasts](contrasts.csv) average eight differences per axis
and law. In the ER block, increasing R from 3 to 6 nm raises δ by 2.52
percentage points on average, increasing d from 10 to 40 nm by 1.37 points,
and increasing F from 7 to 9 V/nm by 4.73 points. Increasing φ from 4.50
to 5.65 eV lowers δ by 5.51 points. These are averages over this design.
The ER gap effect alone ranges from less than 0.001 to 7.40 points.

## Numerical sensitivity

The base controls are inherited from B.5 (32 cap panels, 6 adaptive groups,
12 residence nodes, 0.16 nm launch offset, 0.12 nm charge softening and
2 × 10⁻⁴ fixed-point tolerance). For each law, select the closest case to
5% on each represented side. All FN pairs lie within tolerance, giving
seven selected pairs in total. Each receives three separate repeats.

- Joint refinement to 48 panels, 8 groups and tolerance 5 × 10⁻⁵.
- Two [B.3](../mv08b3/README.md) softening values, 0.06 and 0.16 nm,
  each at the original numerical controls. These change the regularized
  beam model. They do not measure mesh convergence.

All 21 [repeats](sensitivity.csv) preserve the direct 5% decision. The
largest absolute shifts in δ were 0.0354 percentage points or less under
joint refinement, 0.0548 with 0.06 nm softening and 0.0409 with 0.16 nm
softening. The test selects points by the reference result. Repeats do
not increase the sample size for estimating transfer performance.

## Interpretation and limits

A single charge update caught every over-limit case in this set. Tightening
the acceptance cutoff to 4% added six unnecessary rejections. Neither rate
is a guarantee on untested points. The probe and reference share the
electrostatic matrix, finite-band supply for ER, adaptive launch quadrature,
and regularized electron source. The observed agreement cannot reveal
errors common to both. The probe also costs a vacuum trace and a field
update. This study measures decisions, without claiming a speedup.

The 5% criterion does not cover local fields, slopes, collected flux or
optics. The reference is numerical and model-dependent. Automatic selection
remains disabled. Validate margins and measure runtime with fallback before
introducing a production shortcut.

## Reproduction

The default [runner](../../scripts/experiment.sh) audits [base pairs](runs.csv)
and [raw repeats](refinements.csv) and regenerates the [decisions](decisions.csv),
[group scores](scores.csv), [summary](summary.json), contrasts, sensitivity
table and figure under `build/mv08b6/archive-report`. CSV errors and
contrasts are fractions. Multiply by 100 for percentages or percentage
point differences. Currents are in nA. The archive is read-only at runtime.

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv08b6
MV08B6_WORKERS=2 MV08B6_CAMPAIGN=all bash scripts/experiment.sh mv08b6
```

Use `bash scripts/experiment.sh setup` if Python dependencies are absent.
The full calculation uses the existing native C evaluator and writes to
`build/mv08b6`. Campaign `base` reruns the 116 pairs only. Campaign
`fine` selects the 21 repeats from the archived base table. Campaign
`all` selects them from the newly generated base table instead.
[Tests](../../tests/test_mv08b6.py) include a live vacuum probe with the
closed solver disabled, control validation, boundary decisions, and
handling of incomplete predictions.
