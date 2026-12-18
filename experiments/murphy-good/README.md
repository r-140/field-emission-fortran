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

### Repeat the experiment with another metal

For a controlled material comparison, keep the geometry, voltage, mesh, field recovery and ring quadrature fixed. In this cold, ideal-conductor model the only material input is the uniform work function φ. Both laws use the same φ. Changing φ changes the scaled field and the MG factors at every ring, so recompute both currents before integrating. The vacuum field is unchanged.

The [material table](../../src/materials.f90) uses representative polycrystalline values from [Michaelson (1977), Table III](https://doi.org/10.1063/1.323539).

| Metal | Fortran symbol | φ (eV) |
|---|---|---:|
| Tungsten (control) | `W` | 4.55 |
| Molybdenum | `Mo` | 4.60 |
| Platinum | `Pt` | 5.65 |

1. Run tungsten first and compare the summary with [reference.csv](reference.csv). Archive the outputs below with `metal=W` before the next run.
2. In [surface_profile.f90](../../example/surface_profile.f90), change the lookup to `if (metals(w)%symbol == 'Mo') exit` and update the missing-metal error message. Keep `phi = metals(w)%work_function_ev`. For another metal, first add a unique symbol and a sourced work function in eV to the material table. Preserve the existing entries and their order.
3. In [plot_mg.py](../../viz/plot_mg.py), change the pole barrier to `energy = 4.60 - field*1e-9*z` and the figure title from `Tungsten` to `Molybdenum`. For Pt use 5.65 and Platinum. These plotting constants are independent of the Fortran calculation. The current driver selects the metal in source for both surface modes.
4. Run and archive each case from the repository root. The shell variable below labels the archive only. The next run overwrites the working files.

```bash
metal=Mo
fpm test &&
    bash scripts/experiment.sh mg &&
    mkdir -p "build/$metal" &&
    cp build/mg.{csv,png,svg} build/mg-summary.csv "build/$metal/"
```

5. Compare pole fields and ring coordinates with W at each resolution. Check that the barrier survives (f < 1) everywhere. Repeat the 48-to-72 convergence checks for each metal. Compare pole density, total current, MG/FN ratio, effective area and s90. At fixed field the expected current ordering for both laws is W > Mo > Pt. Restore the W selection and plotting constants after the study.

For comparison with an etched specimen, record the measured apex radius, cone angle, crystal orientation, etching method, cleaning and surface condition alongside the work-function source. If the measured shape changes, solve for the new field and report that case separately from the fixed-geometry comparison. Facet-dependent work functions, oxide layers and semiconductor carrier supply require additional modeling.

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
