# MV-04 · Geometry and total emission

## Problem statement

How much of a change in emitted current comes from the local emission
law, and how much comes from the spatial distribution of the field?

## Objective

Hold the Laplace solution and emitting surface fixed **within each FN/MG
pair**. Compare different geometries both at specified electrode biases
and at matched peak fields. Verify the uniform-field limit I = JA.

## Theory

The vacuum potential satisfies ∇²V = 0. On a grounded emitter the extracting
field F is the outward normal derivative of V. With no space charge, scaling
all electrode biases by the same factor scales every F by that factor.
For each local law, integrate I = ∫ J(F,φ) 2πr ds over the emitting surface.
Here s is arc length along a meridian from the pole, or radius on the disk.
Use the same [uniform tungsten work function](../../src/materials.f90)
of 4.55 eV throughout. See [field emission theory](../../docs/theory.md).

## Experimental design

The radius R is 100 nm. The first two cases have exact Laplace solutions.

| Case | Surface and boundary conditions |
| --- | --- |
| Disk | Emitting patch of radius R on an infinite parallel plate, spacing 6R, uniform field V/(6R) |
| Hemisphere | Grounded hemisphere on a grounded plane in a uniform far field E, surface field 3E cos θ. E = 400 V/(6R) in the reference run |
| Cone | Grounded rounded tip of height 4R, half-angle 15°, apex radius R, anode at 6R, outer cell radius 8R |
| Gated tip | Same tip with an ideal thin annular gate at 4.5R and aperture radius 2R |
| Array cell | Same gated geometry with outer radius reduced to 3R to model closer packing |

The numerical cases have a reflecting radial wall and a 400 V anode.
The gate is held at 200 V where present. These are illustrative Spindt-type
dimensions. The hemisphere uses a prescribed far field, with no finite anode.
Only the specified emitter contributes to the integral. The supporting plane,
gate and any current intercepted in transit are excluded.

## Implementation and reproduction

Run from the root with GNU Fortran and fpm. The setup command uses .venv.

```bash
bash scripts/experiment.sh setup
fpm test
mkdir -p build/mv04
fpm run --profile release --example mv04 | sed -n '/^geometry,/,$p' > build/mv04/rings.csv
.venv/bin/python viz/plot_mv04.py build/mv04/rings.csv
```

The [driver](../../example/mv04.f90) calls the [surface sampler](../../src/mv_geometry.f90)
once per band and setting. It solves each numerical geometry once per mesh.
[Grid construction](../../src/tip_grid.f90) fixes gate nodes and uses fractional
cuts at the tip. [SOR](../../src/laplace.f90) stops at a maximum update of
10⁻⁸ V. The [normal derivative](../../src/normal_field.f90) uses separate
curvature corrections for the cap and straight flank. Both laws receive the
same scalar field at each midpoint. The [tests](../../test/test_mv04.f90)
check uniform plates, hemisphere area, gate bias, pole fields and both totals.
The [plotter](../../viz/plot_mv04.py) independently resums J dA and band totals.

In [summary.csv](summary.csv), target 0 denotes the original biases.
Targets 3, 4 and 5 specify peak fields in V/nm. Multiply all reference biases
or the far field by scale. The full CSV contains total and band integrals
(top_I, flank_I) for each setting. Rows top and flank give the resolved
profile at 5 V/nm on the finest grid. Pole fields are evaluated on axis.
Unused columns in integral rows are zero placeholders. Analytic cases have
cells = 0. Currents are in A and densities in A/m².

## Assumptions and trade-offs

The circular cell approximates an interior site in a uniform array.
The calculation omits lattice anisotropy, edge sites, dielectric supports,
thermal effects and space charge. For N identical interior cells the
estimated emitted current is N times the cell current. A finite array
requires site-specific fields. Local cold planar laws may lose accuracy
for strong curvature. Neither law models transport to the collector.

## Results

Simulated currents per site at a matched 5 V/nm peak field, using 512 rings
per band and 48 cells per R for the numerical solutions.

| Geometry | FN (µA) | MG (µA) | MG / FN |
| --- | ---: | ---: | ---: |
| Disk | 0.4640 | 96.86 | 208.75 |
| Hemisphere | 0.05444 | 11.96 | 219.63 |
| Cone | 0.09880 | 21.70 | 219.66 |
| Gated tip | 0.07227 | 15.90 | 219.99 |
| Array cell | 0.06887 | 15.14 | 219.91 |

The mesh sequence uses 16, 32 and 48 cells per R. Across the four settings
and both laws, changing 32 to 48 changed total current by at most 0.77%
relative to the finer result. At the finest resolution doubling midpoint
counts from 256 to 512 changed totals by less than 0.005%. These are
sensitivity checks, not bounds on modeling error or on tiny flank currents.

## Discussion of results

### What changes when the peak field is fixed?

![FN and MG total currents at 5 V/nm and their ratios at three peak fields](currents.png)

Read the left axis logarithmically. The disk emits at peak density over
its entire area. The hemisphere has twice the disk area but emits only
about one eighth of its MG current because the field falls away from the pole.
The right panel gives a ratio of integrated currents. Curved surfaces
sample a range of local gains and consequently differ from the disk.
The fall in gain from 3 to 5 V/nm accompanies increasing absolute current.

### Where does the current originate?

![Local field along the surface and cumulative MG fraction near the apex](profiles.png)

The left panel follows the surface to its base. The right zooms into the
first 140 nm. Read the cumulative fraction at a chosen distance. The disk
reaches 100% at its edge, while the curved tips emit primarily near the pole.
The cone joins the cap at 130.9 nm. At 5 V/nm its straight flank contributes
82.1 pA of MG current versus 21.70 µA for the whole tip. Small local field
differences therefore matter most near the pole in this example.

### What changes at fixed bias?

At 400 V anode and 200 V gate, reducing cell radius from 8R to 3R lowers
the pole field from 4.326 to 4.295 V/nm. The MG current falls from 1.514
to 1.273 µA per site (about 16%). Matching the pole field at 5 V/nm
instead leaves a difference of about 4.7%. Matching the peak removes
one source of variation while preserving differences in surface profiles.

### Experimental comparison

[Li et al., Nature Communications (2025), Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12219010/#Fig2)
report tungsten nanotip measurements opposite gold.
The [open source-data archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC12219010.1/41467_2025_60607_MOESM3_ESM.rar)
contains **Source Data/Figure 2 a-b.xlsx**. Use measured Vm and Im columns,
checking units against the figure. VMG-eff and IMG are model columns.
To test transfer across gaps, reconstruct the measured radius, anode
geometry and spacing, calibrate uncertain inputs on one gap only and
predict the other traces. Check collection efficiency and curvature
before comparing absolute currents. The present geometry is not a fit
to that experiment. The [Madanat benchmark](../tungsten-madanat/README.md)
provides a separate comparison of measured slope magnitudes.

## Conclusion

Equal peak fields leave substantial differences in total current because
the high-field area changes. The model comparison controls electrostatics
within each pair. Agreement with measured currents remains an open test.
