# Where does the current originate?

Theory · [Where the current originates](../../docs/theory/electrostatics/surface-integration.md) · [Convergence and numerical range](../../docs/theory/numerical-methods/convergence.md)

## Problem statement

The [cap convergence study](../cap-convergence/README.md) included the cone in the
electrostatic solution but counted electrons from the cap alone. Does the larger
area of the cone compensate for its weaker field? Hold the geometry, voltage and
emission law fixed and integrate the two surfaces independently.

## Objective

Measure the cone fraction, effective area and arc length supplying 99% of total current.

## Theory

On a smooth equipotential, with positive curvature for a convex sphere and
distance d measured along the outward normal, Laplace's equation gives

$$
V''(0)=-(\kappa_1+\kappa_2)V'(0),\qquad
G(d)=(1+Hd)V(d)/d,\quad H=(\kappa_1+\kappa_2)/2.
$$

On the sphere both curvatures equal $1/R$. On a straight cone the meridional
curvature vanishes and the azimuthal curvature is $n_r/r=\cos\alpha/r$.
The [cone strategy](../../src/normal_field.f90) therefore uses
$R_{\rm eff}=1/H=2r/n_r$ in the existing extrapolator. Both strategies use
$8G(3h)-9G(4h)+2G(6h)$. In the first axial cell the interpolation uses
nodes 0 through 3 to stay above the cathode. Local errors can be larger near
the junction and base because smooth-surface expansions do not hold at edges.

The [elementary Fowler–Nordheim law](../../src/emission.f90) uses a uniform
[work function](../../src/materials.f90) of 4.55 eV. The [band integrator](../../src/cap_current.f90)
uses 8192 midpoint rings on each side of the junction.

$$
\frac{dI}{ds}=2\pi r(s)J(s),\qquad I=I_{\rm cap}+I_{\rm cone},\qquad
A_{\rm eff}=I/J(0).
$$

The area is the equivalent area emitting uniformly at the pole density.
It is distinct from the area enclosing a given fraction of current.
The pole has zero circumference. Although J is high there, the current per
unit arc length peaks about 17.4 nm away. Ring widths differ across the
junction, so compare current per unit length rather than raw ring currents.

The cumulative fraction integrates from the pole to s and divides by I.
Interpolate between ring edges to find s50, s90 and s99. All distances are
along the curved surface. Accumulate the cone independently: subtracting the
cap from the rounded total loses its contribution in double precision.
Near the base the exponential can underflow to zero. The CSV retains ln(J).

## Experimental design

Use the [100 V configuration](../../src/experiment_parameters.f90) with a 400 nm
high grounded W tip of radius R = 100 nm and cone half-angle α = 15°.
The anode is 600 nm above the cathode plane. The outer boundary is at 800 nm.
The [grid solver](../../src/tip_grid.f90) uses the intersection stencil with
SOR. Each mesh supplies a single potential for the whole surface.

Select **Emission: Surface profile** in VS Code or run the following from the
repository root with fpm, GNU Fortran and the Python plotting dependencies installed.

```bash
bash scripts/experiment.sh surface
```

## Implementation

The [surface coordinates](../../src/geometry.f90) use meridional arc length
s from the pole. The junction occurs at $s_j=R(\pi/2-\alpha)=130.90$ nm.
The tangent is continuous there. The curvature changes discontinuously.
We sample on either side and never exactly on the junction or the base edge.

The [driver](../../example/surface_profile.f90) writes one CSV row per ring.
The task saves these to `build/profile.csv`. The [Python analysis](../../viz/plot_surface.py)
writes `build/surface-summary.csv` and plots the finest mesh in `build/surface.png`.
To plot again, run `python3 viz/plot_surface.py build/profile.csv` using the
environment with Matplotlib. For GDB choose **Fortran: Surface profile**.
The raw executable prints all 49,152 rows to stdout.

The [surface test](../../test/test_surface.f90) checks the analytic frustum area
under a uniform cone density, ring sums, the cap interface and a manufactured
radial profile near the base. It does not validate the physical barrier model.

## Assumptions and trade-offs

The integration covers the protruding metal only. The cone remains part of the grounded boundary even if its direct emission is negligible. The calculation uses a uniform work function and the elementary barrier model.

## Results

[Reference summary](reference.csv) for the fixed demonstration domain:

| Cells per R | Cap (A) | Cone (A) | Effective area (nm²) | s99 (nm) |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 3.1921e-28 | 1.5175e-48 | 1904.1 | 51.56 |
| 48 | 3.2661e-28 | 1.4118e-48 | 1891.2 | 51.49 |
| 72 | 3.2957e-28 | 1.3294e-48 | 1884.8 | 51.45 |

From 48 to 72 cells the total changes by 0.91% and the cone alone by
about 5.84%. The latter misses the 5% criterion. Treat its fraction of
roughly 4e-21 as an order estimate.

## Conclusion

At 72 cells per radius, 99% of the current comes from within 51.45 nm of the pole along the surface. Integrating just the cap is adequate for this configuration. Recheck the cone contribution after changing geometry, bias, work function or barrier model.
