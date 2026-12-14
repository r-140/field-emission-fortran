# Tungsten cap current from the vacuum potential

## Question

The [material sweep](../cap-sweep.md) prescribed $F(\theta)=F_{\rm apex}\cos\theta$ over the whole spherical cap. If two profiles agree exactly at the pole, how much does the field away from the pole change the emitted current?

Here both profiles refer to the **same 400 nm tungsten tip**. We hold geometry, voltage, work function and quadrature fixed within each row. Comparing currents across the two separate experiments would also change tip height and field strength.

## From potential to current

1. [Solve once per mesh](../../example/cap_laplace.f90#L23-L29). The [grid builder](../../src/tip_grid.f90#L13) sets the grounded metal and the anode. The [solver](../../src/laplace.f90#L18) computes $\nabla^2 V=0$ in vacuum.
2. [Reconstruct the normal field](../../src/normal_field.f90#L30). For the outward normal into vacuum, $\mathbf E=-\nabla V$ points toward the metal here. The extracting magnitude is $F_n=|\mathbf E\cdot\mathbf n|=\partial V/\partial n$.
3. [Match the pole fields](../../example/cap_laplace.f90#L29-L36). The [cosine model](../../src/cap_current.f90#L38) uses $F_n(0)n_z$. Use `normal_at_apex_v_m` for this normalization. Using `apex_v_m` would mix a derivative error into the profile comparison.
4. [Integrate both profiles](../../src/cap_current.f90#L57) with the same [elementary emission law](../../src/emission.f90#L16). At arc length $s$, a ring of radius $r(s)$ contributes area $2\pi r(s)\,ds$. The pole sets the normalization but has zero ring area.

$$
I_{\rm cap}=2\pi\int_0^{s_{\rm join}} J(F(s),\phi)\,r(s)\,ds,
\qquad J(F,\phi)=\frac{A F^2}{\phi}\exp\left(-\frac{B\phi^{3/2}}{F}\right).
$$

The [measurement wrapper](../../src/cap_current.f90#L47) records the peak ring field. See the [derivative check](../../test/test_normal_field.f90) and [wrapper check](../../test/test_cap_current.f90).

## Reproduce the comparison

Run from the repository root with GNU Fortran and Bash.

```bash
mkdir -p build
gfortran -O3 -std=f2008 -Wall -Wextra -fcheck=all -J build \
    src/{geometry,laplace,tip_grid,experiment_parameters,materials,emission,cap_current,normal_field}.f90 \
    example/cap_laplace.f90 -o build/cap_laplace
./build/cap_laplace | tee build/cap-laplace.csv
```

The grounded cone has height 400 nm, apex radius 100 nm and half-angle 15 degrees.
The anode is at z = 600 nm and 100 V. The outer radius is 800 nm.
Use the intersection stencil and a uniform W work function of 4.55 eV.
These are demonstration inputs, independent of the Madanat samples.

For each mesh, solve once and retain the potential. On each of 8192 midpoint
rings, sample the potential along the outward unit normal at 3h, 6h and 9h,
where h is the mesh step. Tensor-product cubic interpolation uses four points
per coordinate and even reflection about the axis. The forward derivative
(18 V1 - 9 V2 + 2 V3)/(18 h) uses zero surface potential. The positive
derivative is the magnitude of the inward electric field. The mesh must
accommodate the sampling ray and interpolation stencil in vacuum.

Both strategies use the same elementary Fowler–Nordheim law and integrate
J times 2 pi r ds over the spherical cap only. The cone contributes to
electrostatics but its current is excluded. No space charge or image correction.

- `apex_v_m` is the original axial derivative at h and 2h, for comparison.
- `normal_at_apex_v_m` is the new derivative at the pole. It sets the scale
  of the cosine profile, so both models agree there.
- `cap_a` and `cosine_cap_a` compare the reconstructed and cosine profiles.
- `peak_ring_v_m` is the largest sampled field, excluding the pole itself.

## Extension

Implement the deferred `evaluate` binding of `field_model` for another field law.
Pass the object to `integrate_cap`. The solver runs outside the integration loop.
For optional metrics, keep the target alive and attach `measured%inner => model`.
Reset the counters for each run. The wrapper delegates exactly once per sample.
The old prescribed-field sweep uses the cosine strategy directly.

## Mesh study

| Cells per radius | h (nm) | Normal at pole (GV/m) | Cap (A) | Cosine (A) |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 12.5 | 1.09038 | 3.0511e-30 | 1.5349e-30 |
| 16 | 6.25 | 1.15418 | 9.8082e-29 | 5.2284e-29 |
| 24 | 4.1667 | 1.16859 | 2.0251e-28 | 1.1011e-28 |
| 32 | 3.125 | 1.17357 | 2.5862e-28 | 1.4182e-28 |

## Interpreting the reference run

At 32 cells per radius, the numerical profile gives $2.58625\times10^{-28}$ A and the cosine profile gives $1.41822\times10^{-28}$ A. The numerical current is about **82% higher at matched pole field**. This compares two calculations. Neither value is an experimental measurement.

From 24 to 32 cells the pole field rises by only 0.43%, yet the current rises by 27.7%. The exponential term explains the sensitivity. The local logarithmic derivative $d\ln J/d\ln F=2+B\phi^{3/2}/F$ is about 58 near the pole. This local estimate describes sensitivity, not a bound on the integrated current error.

The [mesh targets](../../ROADMAP.md#2-tip-geometry) are 1% for field and 5% for current. **Current convergence remains open.** The [reference CSV](reference.csv) preserves both derivatives and the ring maximum for all four meshes.
