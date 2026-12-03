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

## Planned Data Exchange

The CLI accepts a Fortran namelist and an output directory path. Python writes the namelist, runs the CLI, and reads the CSV output. Lengths are in meters, potential in volts, field in V/m, work function in eV, and current density in A/m².

| File | Fields |
| --- | --- |
| `surface.csv` | `s_m,r_m,z_m,field_normal_v_m,log10_current_density_a_m2` |
| `field.csv` | `r_m,z_m,potential_v,field_magnitude_v_m` for mesh nodes in the vacuum |
| `summary.csv` | `apex_field_v_m,apex_enhancement,current_a` |

At zero extracting field, the current density is zero. Its logarithm is written as `-Inf` and omitted from the plot. The CLI returns a nonzero exit code for invalid inputs or failure to converge. Python displays the diagnostic message.
