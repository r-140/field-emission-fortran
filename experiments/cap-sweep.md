# Rounded-Cap Material Sweep

Theory · [The metal–vacuum energy reference](../docs/theory/metals/work-function.md) · [Quadrature for currents and actions](../docs/theory/numerical-methods/quadrature.md)

## Problem statement

How much does the material change the current if the geometry and local field are held fixed?

## Objective

Compare W, Mo and Pt at each prescribed apex field.

## Theory

In $J=(AF^2/\phi)\exp(-B\phi^{3/2}/F)$, increasing $\phi$ reduces both the prefactor and the transmission probability.

Primary references for the [emission equation](https://doi.org/10.1098/rspa.1928.0091) and the [near-apex cosine law](https://arxiv.org/abs/1810.11830). The generalized law in the paper applies near the apex. This example approximates its radial dependence with the spherical normal and extends it over the cap. Work-function inputs come from the [materials review](https://doi.org/10.1049/ema3.70019).

## Experimental design

Use a 10 µm high cone with a 100 nm spherical apex radius and a 15° cone half-angle. Sweep the prescribed apex field from 3 to 5 GV/m for W, Mo, and Pt with illustrative work functions of 4.55, 4.60, and 5.65 eV, respectively.

Use 41 fields at 0.05 GV/m intervals, including both endpoints.

## Implementation

The Fortran example divides the cap into 8192 midpoint rings. For each ring it samples the surface via `surface_point`, applies the local approximation $F=F_{apex}n_z$, calls the elementary Fowler–Nordheim function and accumulates $J(F,\phi)2\pi r\,ds$. The cone contributes the tangent junction and defines the cap extent. The integral covers the cap. The field is prescribed, so the resulting curves are calculated $I(F_{apex})$ curves.

Follow the [metal and field loops](../example/cap_sweep.f90), [work functions](../src/materials.f90), [cosine profile](../src/cap_current.f90), [ring quadrature](../src/cap_current.f90) and [current density](../src/emission.f90). See the [run commands](README.md#rounded-cap-sweep-and-tungsten-slope-comparison).

## Assumptions and trade-offs

These representative values also appear in Table III of [Michaelson’s experimental compilation](https://doi.org/10.1063/1.323539). The table gives separate values for specific crystal faces, such as 4.63 eV for W(100) and 5.25 eV for W(110). The sweep assigns each metal a single work function over the entire cap.

Prescribing the field removes voltage and anode geometry from the comparison.

## Results

At 4 GV/m the calculated currents are 1.058 nA for W, 0.785 nA for Mo and 1.121 pA for Pt.

## Conclusion

At 4 GV/m the W cap emits about 944 times the Pt current under this model. The [Laplace comparison](cap-laplace/README.md) tests the field assumption separately using a shorter tip.
