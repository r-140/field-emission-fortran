# Architecture

## Planned Repository Layout

~~~text
field-emission-fortran/
├── README.md
├── ROADMAP.md
├── docs/
│   ├── architecture.md
│   └── theory.md
├── fpm.toml
├── src/
│   ├── geometry.f90
│   ├── electrostatics.f90
│   ├── emission.f90
│   └── result_io.f90
├── app/
│   └── main.f90
├── test/
├── examples/
└── viz/
    ├── app.py
    └── plots.py
~~~

Fortran defines the geometry, solves Laplace’s equation, and computes emission. The emission module takes the local field and work function as inputs, so it can be validated on a planar emitter before the tip geometry is implemented. The visualization reads the same files as the batch workflows.

## Boundary-Value Problem

In the axisymmetric vacuum region, the potential satisfies Laplace’s equation

$$
\frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial V}{\partial r}\right)
+\frac{\partial^2 V}{\partial z^2}=0.
$$

The cathode and tip are held at zero potential, and the anode is held at the applied voltage. The anode height equals the tip height plus the gap. A symmetry condition applies on the axis within the vacuum. The distant radial boundary uses the linear potential profile of a parallel-plate capacitor. The effect of this approximation is checked by increasing the radius of the computational domain.

The initial profile is a spherical cap joined tangentially to a cone. The cap radius sets the radius of curvature at the apex, and the cone half-angle is measured from the axis. Arc length along the surface is measured from the apex. With the normal pointing from the metal into the vacuum, the extracting field is $F=\partial V/\partial n$ where this derivative is positive. The local law $J(F,\phi)$ gives the surface current density. Integrating over the protruding emitter uses the area element $dA=2\pi r\,ds$. Mesh resolution is checked separately near the apex because the exponential dependence of the current amplifies errors in the field.

The apex field enhancement factor is defined relative to the parallel-plate field $V_a/(h+g)$, where $h$ is the tip height and $g$ is the gap from the apex to the anode.

### Uniform-grid Laplace solver

The `laplace` module uses Gauss–Seidel sweeps on a rectangular $(r,z)$ grid. The caller prescribes the potentials on both axial end planes and the outer radial boundary. Away from the axis, centered differences give the radial neighbor weights $(1\pm\Delta r/(2r_i))/\Delta r^2$. The solver reports convergence when the largest potential update in a sweep is at most the specified tolerance in volts.

On the axis, symmetry gives $V_r(0,z)=0$ and $\lim_{r\to0}V_r/r=V_{rr}(0,z)$. Reflecting the first radial neighbor across the axis yields the discrete equation

$$
\frac{4(V_{1,j}-V_{0,j})}{\Delta r^2}
+\frac{V_{0,j+1}-2V_{0,j}+V_{0,j-1}}{\Delta z^2}=0.
$$

The Laplace test checks two exact solutions. For parallel plates, set the cathode to zero, the anode to $U$, and the outer edge to $Uz/d$. The expected potential is $V=Uz/d$ everywhere, and the extracting field on the cathode is $U/d$. A second case prescribes the harmonic profile $V=z^2-r^2/2$ on the boundaries. Its nonzero radial and axial terms cancel, so it checks the axis stencil even though the parallel-plate profile has no radial variation.

### Rounded-tip apex field experiment

The example uses a 400 nm high cone with a 100 nm apex radius and a 15° half-angle. The planar anode is 200 nm above the apex at 100 V, and the outer radial boundary is at 800 nm. Mark nodes inside the tip as grounded to approximate the curved boundary on the rectangular grid. Take the normal derivative at the apex with a second-order forward difference along the axis. Boundary representation on the grid also contributes to the field error.

Run from the repository root:

```bash
mkdir -p build/laplace &&
gfortran -O2 -std=f2008 -Wall -Wextra -fcheck=all -J build/laplace \
    src/laplace.f90 test/test_laplace.f90 -o build/laplace/test_laplace &&
./build/laplace/test_laplace &&
gfortran -O2 -std=f2008 -Wall -Wextra -fcheck=all -J build/laplace \
    src/geometry.f90 src/laplace.f90 src/tip_grid.f90 src/experiment_parameters.f90 \
    example/tip_laplace.f90 -o build/laplace/tip_laplace &&
./build/laplace/tip_laplace
```

The CSV reports the mesh resolution, outer radius, apex field, and apex enhancement. The first four cases use 8, 16, 24, and 32 cells per apex radius at a fixed outer radius of 800 nm. To isolate the outer-boundary effect, compare the three cases at 16 cells per apex radius and outer radii of 800, 1200, and 1600 nm. Compare each field change relative to the finer mesh or larger domain in the pair. This experiment assesses apex field sensitivity. Surface field and current convergence require separate checks.

## Planned Data Exchange

The CLI accepts a Fortran namelist and an output directory path. Python writes the namelist, runs the CLI, and reads the CSV output. Lengths are in meters, potential in volts, field in V/m, work function in eV, and current density in A/m².

| File | Fields |
| --- | --- |
| `surface.csv` | `s_m,r_m,z_m,field_normal_v_m,log10_current_density_a_m2` |
| `field.csv` | `r_m,z_m,potential_v,field_magnitude_v_m` for mesh nodes in the vacuum |
| `summary.csv` | `apex_field_v_m,apex_enhancement,current_a` |

At zero extracting field, the current density is zero. Its logarithm is written as `-Inf` and omitted from the plot. The CLI returns a nonzero exit code for invalid inputs or failure to converge. Python displays the diagnostic message.

The `intersections` mode places the zero-potential boundary at the analytic cap or cone intersection with a radial or axial grid line leading into the metal. The solver uses unequal-spacing finite differences between that intersection, the vacuum node, and the opposite grid neighbor. The apex is aligned with an axial grid plane in both modes. The default `staircase` mode uses the original grounded grid nodes. See the [experiment index](../experiments/README.md#rounded-tip-electrostatics) for the comparison commands.

At an outer radius of 800 nm, refining from 24 to 32 cells per apex radius changes the field by 1.86% in staircase mode and 0.19% in intersection mode, relative to the finer grid. At 32 cells, the fields are 1.999 and 1.176 GV/m, respectively. The intersection mode meets the 1% apex-field refinement target for this pair of meshes. This check does not assess convergence of the surface field or integrated current.
