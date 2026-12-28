# MV-05 · Effective emitting area

## Problem statement

At equal peak field, how much of a tungsten surface supplies the emitted current?

## Objective

Compare FN and cold MG on the five [MV-04 geometries](../mv04/README.md).
Report the per-site current, effective area and distances enclosing 50%, 90%
and 99% of the current for each law.

## Theory

For each law use its own pole density in A_eff = I / J_pole.
This is the area of a uniform patch emitting the same current at that density.
The distance s_p solves ∫₀ˢᵖ J(s) 2πr(s) ds = p I along the meridian.
On a uniform disk these definitions give A_eff = πR² and s_p = R√p.

## Experimental design

Use the MV-04 tungsten work function, R = 100 nm, the reference biases
(target 0) and matched peak fields of 3, 4 and 5 V/nm. The full
[reference CSV](grid.csv) contains 264 rows. Cells counts grid steps per
radius (0 for exact fields), n counts midpoint rings per band.

```bash
bash scripts/experiment.sh setup
fpm test
mkdir -p build/mv05
fpm run --profile release --example mv05 | sed -n '/^geometry,/,$p' > build/mv05/grid.csv
.venv/bin/python viz/plot_mv05.py build/mv05/grid.csv
```

## Implementation

The [driver](../../example/mv05.f90) varies the ring count on each fixed
Laplace solution. The [integrator](../../src/mv_area.f90) sums midpoint
contributions in order from the pole through the flank and interpolates
cumulative current between ring edges. The pole field is evaluated separately.
[Tests](../../test/test_mv05.f90) check the exact disk solution and cone
regressions. The [plotter](../../viz/plot_mv05.py) reports refinement changes.

## Assumptions and trade-offs

The MV-04 cold, local barrier assumptions apply. The array represents one
interior site in a circular reflecting cell. Distances are surface arc lengths.
Linear interpolation assumes uniform current per unit arc length within a ring.

## Results

At 5 V/nm with 1,024 rings per band and 48 cells per radius on numerical tips:

| Geometry | I MG (µA/site) | FN area (nm²) | MG area (nm²) | MG s50 (nm) | MG s90 (nm) | MG s99 (nm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Disk | 96.86 | 31416 | 31416 | 70.71 | 94.87 | 99.50 |
| Hemisphere | 11.96 | 3686 | 3878 | 28.79 | 50.68 | 68.42 |
| Cone | 21.70 | 6689 | 7039 | 38.94 | 69.04 | 93.67 |
| Gated tip | 15.90 | 4893 | 5157 | 33.41 | 59.70 | 82.19 |
| Array cell | 15.14 | 4663 | 4912 | 32.56 | 57.99 | 79.51 |

## Discussion of results

![Effective area and distances enclosing 50%, 90% and 99% of the current for FN and MG](footprint.png)

The left bars compare equivalent uniform areas. On the disk, changing the
emission law changes current and pole density by the same factor. Their ratio
therefore stays at πR². On the cone the MG area is about 5.2% larger. The
relative enhancement from MG grows away from the pole as the field decreases.

On the right, follow each row from circle to square to triangle. For the cone,
90% of MG emission comes from the first 69.04 nm along the surface, compared
with 67.53 nm for FN. The cap reaches the flank at 130.9 nm, beyond both
99% markers. The array result is per tip. A higher packing density can
increase current per substrate area even when individual sites emit less.

At fixed finest field resolution, increasing 512 to 1,024 rings changed
effective area by at most 0.0011% and distances by less than 0.0021%.
Holding 1,024 rings fixed and changing 32 to 48 cells per radius changed
area by at most 0.51% and distances by less than 0.19%. Each comparison
uses the finer result as denominator across all biases and both laws.

## Conclusion

The cone has the largest effective area among the curved surfaces tested
at 5 V/nm. Its high-current region fits within the spherical cap. The
integrated area and the distance containing a given fraction describe
different properties of the same emission profile.
