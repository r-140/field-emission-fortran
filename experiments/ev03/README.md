# EV-03 · Geometry sensitivity of tungsten nanogap emission

## Problem statement

[EV-02](../ev02/README.md) overpredicts Li et al.'s measured currents for a 4 nm
W apex by approximately two (FN) and four (MG) orders of magnitude. Can changes
in the assumed geometry account for the difference before changing the tunnelling
law or adding voltage losses?

## Objective

Quantify the effect of changes in apex radius, spherical arc extent, flank slope
and emitter height independently at the same measured voltages. Compare both
emission laws on the same field. Test whether a change that improves an aggregate
current ratio also improves prediction at every gap and current level. No
parameter is selected by fitting the data.

## Theory

For a fixed geometry and gap, the empty-vacuum Laplace problem is linear in bias.
The unit-voltage BEM solution gives the extracting normal field per volt,
\(k(s)\), in nm⁻¹. At bias V the local field is F(s) = V k(s). Total current
is the integral I = ∫ J(F, φ) 2πr ds over the exposed sphere and flank. Both the
field and area change with geometry. The cap's radius is not a pure multiplicative
field factor: changing R at fixed gap also changes d/R and the local proximity
of the planar anode.

Use the unchanged elementary FN and cold MG laws and 4.5 eV work function from
[EV-02](../ev02/README.md). MG includes the planar image interaction, not the
curvature of the tunnelling barrier. If the scaled field f = 1.43996454784 F/φ²
(F in V/nm, φ in eV) reaches one on any emitting panel, neither member of the
paired comparison is scored. This is the common EV-02 model-domain mask.

## Experimental design

Baseline: 4 nm radius, 1600 nm total height, 135° meridional arc and flank slope
0.22, eight anode gaps (5, 10, 15, 20, 25, 30, 50 and 80 nm). The apex-to-anode
gap is fixed in each sweep. One physical parameter changes at a time:

| Parameter | Values (including baseline) | Other parameters |
| --- | --- | --- |
| Radius (nm) | 3, 4, 5, 6, 8, 12, 16 | H = 1600 nm fixed (not H/R) |
| Arc extent (degrees from pole) | 120, 135, 150 | R = 4 nm, slope = 0.22 |
| Flank dr/d(depth) | 0.15, 0.22, 0.30 | R = 4 nm, arc = 135° |
| Total height (nm) | 800, 1600, 3200 | R = 4 nm, arc = 135°, slope = 0.22 |

These are sensitivity scenarios, not measured confidence intervals. In particular,
12–16 nm are deliberately large deviations from the reported 4 nm radius.

At each gap use the three first rising crossing voltages for 2, 10 and 50 nA
in the checked-in [EV-01 summary](../ev01/summary.csv). There are 24
sampling locations (not 24 statistically independent observations) per geometry.
The source crossing voltages are rounded and interpolated; do not identify them
with individual raw measured points. This reduced comparison is distinct from
EV-02's 175 raw measured points above 2 nA. It requires no download or author-MG
voltage series. No interpolation of model currents and no fitting are performed.

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m pip install -r experiments/ev02/requirements.txt
fpm test
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s test -p 'test_ev0[23].py' -v
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev03.py
# Or: bash scripts/experiment.sh ev03
```

The default run calls the existing Fortran EV-02 example. To repeat the independent
quadrature reference used for this report, without any Fortran compiler:

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev03.py --engine reference --output build/ev03-reference
```

## Implementation

- [Parameterized geometry and BEM](../../viz/ev02_field.py): the existing EV-02
  defaults are unchanged. Keep 64/128 arc panels, 2n flank panels and n back
  panels. The geometric flank spacing length is R/4 nm for EV-03 (1 nm for the
  baseline), so the panel sizes near the neck scale with the sphere radius.
  The initial fixed 1 nm spacing gave negative numerical fields for R = 12 and
  16 nm; those solves were invalid rather than physically negative emission.
- [EV-03 driver](../../viz/ev03.py): solve the unit-voltage field once per gap,
  geometry and mesh; call the existing [EV-02 Fortran driver](../../example/ev02.f90)
  in one batch, using the first integer in its file protocol as an opaque case
  identifier. It delegates to [nanogap](../../src/nanogap.f90), which integrates
  the same local laws over the same ring areas. EV-02 itself remains runnable.
- [Independent reference](../../viz/ev03_reference.py): use 256-point angular
  Gauss–Legendre quadrature for the planar SN factors rather than the Fortran
  angular midpoint rule; keep FN constants, work function and the common mask.
  The reference is explicit (`--engine reference`), not the production default.
- [Tests](../../test/test_ev03.py): check the baseline field, one-factor design,
  fixed height and increasing radius, bad input, common barrier mask, scoring
  coverage, uniform patch area and the EV-02 local regression. Compare 128- and
  256-point angular quadrature at a representative gap and voltage.

Each output row contains both physical and numerical inputs, the fine current,
coarse current, peak field, scaled fields, field ratio and current ratio relative
to the baseline where valid. The summary contains the median of pointwise
I_pred/I_target, RMS log₁₀ ratio (decades), count, missing/invalid-domain count and
maximum relative coarse-to-fine mesh changes. A failed field solve and a
suppressed barrier are different statuses. Invalid rows are retained and cannot
be silently scored. Mesh targets are 1% peak field and 5% current, relative to
the fine value; `mesh_fail` counts violations among the valid rows.

## Assumptions and trade-offs

The sphere, neck and linear flank are an approximation to the source geometry.
The anode is an infinite plane; the surface is uniform tungsten. No series
loss, contact potential, work-function variation, temperature, vacuum charge or
barrier curvature is introduced. Studying these factors requires separate controls.
An agreement of a median ratio with one is not validation, particularly if it
requires a radius inconsistent with microscopy or if errors change sign with gap.

## Results

The checked-in [comparison.csv](comparison.csv) and [summary.csv](summary.csv)
are **independent Python-quadrature reference calculations**, not a Fortran run.
The local Fortran regression values from EV-02 were reproduced by the reference
engine; the full Fortran execution must be reproduced locally with the default
command above. Eleven EV-02/EV-03 Python tests passed. No Fortran compiler or fpm
was installed in the environment used to generate these reference files.

| Radius (nm) | Valid points per law | Median FN / target | Median MG / target | FN RMS decades | MG RMS decades |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 23 / 24 | 501 | 51,701 | 2.722 | 4.743 |
| 4 | 24 / 24 | 143 | 18,066 | 2.173 | 4.266 |
| 5 | 24 / 24 | 46.0 | 7,062 | 1.688 | 3.833 |
| 6 | 24 / 24 | 15.6 | 2,423 | 1.254 | 3.432 |
| 8 | 24 / 24 | 2.15 | 433 | 0.618 | 2.718 |
| 12 | 24 / 24 | 0.0803 | 18.3 | 1.259 | 1.668 |
| 16 | 24 / 24 | 0.00582 | 1.54 | 2.358 | 1.322 |

The 3 nm case at 5 nm gap and the 50 nA crossing is outside the common barrier
domain (f = 1.0125); its aggregate is therefore not directly comparable to
complete cases. All valid points meet the stated mesh-change targets. The
largest peak-field change is 0.064%, and the largest current change is 0.221%.
For R = 3, 8, 12 and 16 nm, checks at the 10 nA crossing, gaps 5 and 80 nm,
and 128 arc panels doubled the flank clustering length relative to EV-03. The
largest changes were below 0.000022% for peak field and 0.00034% for current.
This verifies those targeted mesh settings, not physical geometry accuracy.

## Discussion of results

![Current ratios at the 10 nA crossing as the radius changes, by gap](radius.png)

The dashed line is exact agreement with 10 nA; the vertical dotted line marks
the measured 4 nm radius. At 5 nm gap and 27.492 V, the baseline peak field is
10.69 V/nm and MG predicts about 234,608 nA. R = 16 nm reduces the peak to
6.69 V/nm and MG predicts 7,998 nA, still about 800 times the 10 nA target.
At 80 nm gap and 56.7724 V, the same 16 nm radius predicts just 0.985 nA (0.0985
of target). Thus a radius change does not act as a common field scale across gaps.
In the small-gap regime the anode proximity constrains the field reduction.

![Median current ratios for the individual geometric changes](sensitivity.png)

The median MG ratio of 1.54 at 16 nm looks encouraging in isolation, but the
RMS error is 1.322 decades, whose multiplicative equivalent (10^RMS) is about
21, not a mean current ratio, and the example above shows widely different errors. Do not
interpret this as a fitted physical radius or as a validated current model.
At 4 nm, the arc-angle and flank scenarios shift the median MG ratio between
14,396 and 24,554; halving or doubling the height changes it by less than 0.5%.
None explains the original discrepancy. The relative importance of these
parameters is conditional on the specified geometry and ranges.

## Conclusion

Radius is the dominant tested geometry parameter. Increasing it can suppress
current by orders of magnitude while leaving large gap-dependent residuals.
Within the chosen one-factor scenarios neither FN nor cold MG with planar
barriers independently reproduces all eight gaps. The median alone can hide
opposite-sign errors. Preserve EV-02/EV-03 as controls and next quantify
curvature of the tunnelling barrier at the reported radius (EV-04), before
introducing voltage loss or fitting empirical corrections (EV-05).
