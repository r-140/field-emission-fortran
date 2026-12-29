# EV-07A — Work-function sensitivity

## Problem Definition

Determine how a spatially uniform work function changes current and how a spatially varying work function changes the emission map.

![Work-function sensitivity: conceptual schematic](figures/work-function.svg)

*Original conceptual illustration. Not a micrograph, measured emission map, or numerical result.*

## Goal

Sweep uniform work function values and compare with a surface-dependent map at identical geometry, applied voltage, mesh, and emission law. Report current, local current density, and Fowler–Nordheim-style plots.

## Short Theory

For a fixed field, compute $I=\int_S J(F_n(\mathbf r),\Phi(\mathbf r))\,dS$. Treat surface-dipole electrostatic effects as a separate optional coupling, not automatically implied by changing $\Phi$.

## Experiment Description

Use a controlled work-function sweep and compare the baseline FN, MG, and energy-resolved emission variants, where available.

## Implementation

This experiment is a **proposed extension**, not an assertion that the corresponding solver or interface is already implemented. Preserve existing baseline models and numerical defaults. Introduce surface physics as an optional composable layer with an explicit `baseline` configuration. Export model identifiers, mesh settings, tolerances, material parameters, and a reproducible run command with each result.

## Assumptions and compromises

- Begin with a metallic tungsten emitter and a prescribed geometry; do not treat an illustrative micrograph as measured input.
- Separate frozen-field calculations from fully coupled space-charge calculations.
- Do not infer microscopic surface activity uniquely from a single measured I–V curve.
- Images are original explanatory schematics, **not experimental photographs or measured emission patterns**.

## Results

Pending implementation and validated numerical runs. Record raw CSV outputs, uncertainty/convergence checks, and comparisons against unmodified baseline configurations.

## Conclusion

To be completed from reproducible numerical results; no numerical outcome is assumed in advance.
