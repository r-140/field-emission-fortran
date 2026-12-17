# Planar emission and numerical checks

Theory · [A linear field and the triangular barrier](../docs/theory/foundations/triangular-barrier.md) · [The elementary Fowler–Nordheim equation](../docs/theory/metals/fowler-nordheim.md)

## Problem statement

Does the current-density implementation reproduce the triangular-barrier exponent?

## Objective

Check monotonicity, the Fowler–Nordheim slope and the independently integrated WKB exponent.

## Theory

For $J=AF^2\exp(-B\phi^{3/2}/F)/\phi$, plotting $\ln(J/F^2)$ against $1/F$ gives a slope of $-B\phi^{3/2}$. The WKB action gives the same exponent for a triangular barrier.

## Experimental design

Sweep 1–5 GV/m at 4.5 eV for the slope. For WKB, combine 1, 3 and 5 GV/m with 3, 4.5 and 5.5 eV using 65,536 intervals. Run the [checks and plot commands](README.md#planar-emission-and-numerical-checks) from the repository root.

## Implementation

The first two rows test emission. The remaining checks support the curved-tip experiments.

| Check | What should hold? | Implementation |
| --- | --- | --- |
| Planar emission | At fixed $\phi$, $J$ increases with $F$. The slope of $\ln(J/F^2)$ against $1/F$ is $-B\phi^{3/2}$. | [Log density](../src/emission.f90), [slope test](../test/test_planar_emitter.f90), [plot](../viz/plot_planar.py) |
| Triangular barrier | Does numerical WKB integration recover the exponential term? Compare $2\int \sqrt{2mU(x)}\,dx/\hbar$ across the barrier with $B\phi^{3/2}/F$. | [Barrier integration](../test/test_triangular_barrier.f90), [model exponent](../src/emission.f90) |
| Rounded tip | Do the cap and cone meet with a common tangent? A jump in the normal would distort the local field. | [Surface coordinates and normals](../src/geometry.f90), [geometry test](../test/test_tip_geometry.f90) |
| Laplace solver | Can the stencil reproduce a linear potential and a harmonic quadratic? Check the grounded intersections separately. | [Solver](../src/laplace.f90), [reference solutions](../test/test_laplace.f90) |
| Voltage scaling | Doubling voltage should double the apex field and preserve enhancement at fixed geometry. | [Grid test](../test/test_tip_grid.f90) |
| Field reconstruction | A known polynomial gives exact directional derivatives on the axis and off grid. | [Derivative test](../test/test_normal_field.f90) |
| Cap integration | Wrapping a field model must preserve its current and record one evaluation per ring. | [Decorator test](../test/test_cap_current.f90) |

## Assumptions and trade-offs

The triangular barrier omits image forces. The WKB tolerance allows for quadrature and rounded model constants.

## Results

The [planar test](../test/test_planar_emitter.f90) expects $\log_{10}(J/[1\,\mathrm{A\,m^{-2}}])=3.04923$ at 3 GV/m and 4.5 eV. The WKB test accepts a maximum relative exponent error of $10^{-6}$. These are reference checks.

## Conclusion

Agreement establishes consistency with the elementary model. Assessing the barrier approximation itself requires a different barrier or experimental data.
