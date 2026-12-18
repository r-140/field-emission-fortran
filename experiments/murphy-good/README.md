# Cold Murphy–Good versus elementary Fowler–Nordheim

## Problem statement

Does the image potential change where the tungsten tip emits, or mainly how much it emits?

## Objective

Measure the change in total current and arc lengths supplying 50%, 90% and 99% of it. Require less than 1% change in pole field and 5% in total current between the two finest grids.

## Theory

For field F in V/m and work function φ in eV, use the [cold law](../../docs/theory/murphy-good.md)
J = A F² exp(−v B φ³ᐟ²/F)/(φ t²). Elementary FN sets v = t = 1.
The image term −Q/z lowers the barrier, with Q = 0.35999113696 eV nm for z in nm.
The scaled field is f = 4 Q (F × 10⁻⁹)/φ². Zero field gives zero density.
For f ≥ 1 the barrier is suppressed and this implementation rejects the calculation.

## Experimental design

Run from the repository root with fpm and the Python requirements installed.

```bash
fpm test
bash scripts/experiment.sh mg
```

Use the [original tip](../../src/experiment_parameters.f90) at 100 V, 400 nm height, 100 nm radius, 15° half-angle, 600 nm anode height and 800 nm domain radius. Keep φ = 4.55 eV. Solve once at each of 32, 48 and 72 cells per radius. Use 8192 midpoint rings on each side of the cap–cone junction.

## Implementation

The [driver](../../example/surface_profile.f90) checks identical normal fields for both passes through the [integrator](../../src/cap_current.f90). It sums J times 2πr ds separately on each band. [MG](../../src/murphy_good.f90) uses angular quadrature for both factors. The [tests](../../test/test_murphy_good.f90) independently integrate the WKB action in scaled distance and check the supply factor. The [analysis](../../viz/plot_mg.py) writes build/mg-summary.csv and plots. Subtract ln_j from mg_ln_j in build/mg.csv for local log gain where ring currents underflow.

## Assumptions and trade-offs

The surface field includes the same curvature correction for both laws. The microscopic barrier is locally planar. Temperature, facets, space charge and curvature of the tunneling barrier are excluded. The angular rule uses 64 to 16384 nodes. The sampled f range was 0.0000572 to 0.08198. Accuracy beyond this range, especially near suppression, requires separate checks.

## Results

![Barrier, density and cumulative fraction](mg.svg)

[Reference CSV](reference.csv) includes pole densities, both bands, effective area and quantiles. All values are simulations.

| Cells per radius | Pole field (GV/m) | FN (A) | MG (A) | MG/FN |
|---:|---:|---:|---:|---:|
|32|1.177721|3.19215e-28|2.40804e-25|754.36|
|48|1.178321|3.26611e-28|2.46285e-25|754.06|
|72|1.178572|3.29570e-28|2.48477e-25|753.94|

From 48 to 72, relative to 48, pole field changed by +0.0213%, FN current by +0.906% and MG current by +0.890%. Both targets pass. The MG cone current changed by −5.82% and accounts for only 6.64e-21 of the total. The cone alone has not reached 5% convergence.

FN reproduces the [original rows](../surface-profile/reference.csv). An independent check using weighted adaptive integration in scaled distance on 147 rings, including the field extrema, gave a maximum absolute error below 2e-10 in ln J.

## Conclusion

At 72 cells per radius the pole density increases by 743.14 times. The effective area I/J_pole increases from 1884.83 to 1912.22 nm². Their product gives the total gain of 753.94. The lower fields away from the pole receive a slightly larger relative correction. The arc length supplying 90% of the current grows only from 36.76 to 37.02 nm.
