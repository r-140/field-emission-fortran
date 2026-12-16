# Does curvature improve convergence of the emitted current?

## Problem statement

The [original cap study](../cap-laplace/README.md) found a 27.7% current change
from 24 to 32 cells per apex radius despite a pole field change below 1%.
Can we reduce the error in the normal derivative without changing the potential?

## Objective

Test both strategies against the 1% field and 5% current refinement targets and estimate the limiting cap current.

## Theory

Let d be distance into the vacuum along a unit normal. For a smooth spherical
equipotential of radius R, the tangential Laplacian vanishes at the surface.
Laplace's equation gives

$$
V''(0)=-2V'(0)/R,\qquad G(d)=(1+d/R)V(d)/d=V'(0)+O(d^2).
$$

Both methods sample the grounded solution by tensor cubic interpolation.
The baseline uses the forward derivative at zero with spacing 3h.
The corrected method interpolates G to zero from distances 3h, 4h and 6h:

$$
F_n \approx 8G(3h)-9G(4h)+2G(6h).
$$

For three increasing resolutions with common ratio q and monotone, contracting
increments, assume $I(h)=I_0+C h^p$ to leading order. Then

$$
p=\frac{\ln[(I_2-I_1)/(I_3-I_2)]}{\ln q},\qquad
I_0\approx I_3+\frac{I_3-I_2}{q^p-1}.
$$

## Experimental design

Use Bash, GNU Fortran and a Python environment with the repository requirements.

```bash
mkdir -p build
gfortran -O3 -std=f2008 -Wall -Wextra -fcheck=all -J build \
    src/{geometry,laplace,tip_grid,experiment_parameters,materials,emission,cap_current,normal_field}.f90 \
    example/cap_convergence.f90 -o build/cap_convergence &&
    ./build/cap_convergence > build/cap-convergence.csv &&
    python3 viz/plot_convergence.py build/cap-convergence.csv
```

### Independent tests

The [concentric spheres test](../../test/test_spheres.f90) bypasses the solver.
For a grounded sphere of radius R inside a shell at radius 2R and voltage U,
the exact potential is $V(\rho)=2U(1-R/\rho)$, so $F_n=2U/R$.
On a radial ray, G is constant for exact samples. The test checks the pole and
75 off-axis directions. At 32 cells per radius the maximum relative field errors
are 0.2977% (forward) and 0.00162% (corrected), including interpolation.

The [relaxation test](../../test/test_relaxation.f90) compares both potential
arrays and pole fields at 8 cells per radius. Gauss–Seidel took 5358 sweeps
and SOR at 1.8 took 608. These are iteration counts, not timings.
The [solver](../../src/laplace.f90) defaults to Gauss–Seidel. The study uses
SOR with the empirical factor $2/(1+4h/H)$, where H is the anode coordinate.
The stopping threshold is a maximum applied update of 1e-10 V per sweep.
This is not a bound on the solution error. To run both tests:

```bash
for name in test_spheres test_relaxation; do
    gfortran -O3 -std=f2008 -Wall -Wextra -fcheck=all -J build \
        src/{geometry,laplace,tip_grid,experiment_parameters,materials,emission,cap_current,normal_field}.f90 \
        test/"$name".f90 -o build/"$name" && build/"$name" || break
done
```

## Implementation

The [driver](../../example/cap_convergence.f90) solves once per mesh and passes
the same potential to two [derivative strategies](../../src/normal_field.f90).
The [integrator](../../src/cap_current.f90) uses the same 8192 rings and
[W work function](../../src/materials.f90) of 4.55 eV in both cases.
The [geometry and bias](../../src/experiment_parameters.f90) are unchanged:
100 nm radius, 400 nm height, 15° half-angle, 600 nm anode coordinate,
800 nm outer radius and 100 V. Only the spherical cap emits in this calculation.

The [analysis script](../../viz/plot_convergence.py) prints signed relative changes,
observed orders and limiting values in SI units. It writes `build/convergence.png`.
To skip the solve, pass [reference.csv](reference.csv) to the same script.

## Assumptions and trade-offs

This comparison changes both the distances and the curvature term. It measures
their combined effect. Both formulas have third-order truncation error on smooth
exact data. The observed order also depends on the mesh solution and interpolation.
Use the correction only on spherical portions of a grounded equipotential with
vacuum outside. The radius is the local sphere radius, not the cone radius.

Richardson extrapolation assumes a dominant power of mesh spacing over each triplet.

## Results

Changes below use the coarser value as denominator.

| Cells per radius | Forward field | Corrected field | Forward current | Corrected current |
| --- | ---: | ---: | ---: | ---: |
| 24 to 32 | 0.4259% | 0.0739% | 27.7070% | 3.4939% |
| 48 to 72 | 0.1048% | 0.0213% | 6.0407% | 0.9063% |
| 64 to 72 | 0.0204% | 0.0044% | 1.1429% | 0.1821% |

The corrected strategy passes the 1% field and 5% current mesh-change targets
even for the 1.5-fold refinement from 48 to 72. At 72 cells the corrected
cap current is $3.29570\times10^{-28}$ A.

| Cells | Corrected current order | Estimated limit (A) |
| --- | ---: | ---: |
| 24, 36, 54 | 2.1703 | 3.31787e-28 |
| 36, 48, 64 | 2.2486 | 3.31567e-28 |
| 32, 48, 72 | 2.2585 | 3.31546e-28 |

## Conclusion

The last estimate is about 0.6% above the finest calculation. This is a
discretization estimate for this fixed domain and emission law. It does not
bound error in the physical model or include current from the cone.
