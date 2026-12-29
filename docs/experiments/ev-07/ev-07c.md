# EV-07C — Effective emitting area

## Problem Definition

Distinguish current suppression caused by reduced active surface from suppression caused by increased work function.

![Effective emitting area: conceptual schematic](figures/emission-pattern.svg)

*Original conceptual illustration. Not a micrograph, measured emission map, or numerical result.*

## Goal

Sweep active fractions and spatial masks; compare uniform, clustered, and apex-localized masks at equal nominal active fraction.

## Short Theory

Use $I=\int_S a(\mathbf r)J(F_n(\mathbf r),\Phi(\mathbf r))\,dS$ with $0\leq a\leq1$. A spatial mask may change space charge in the coupled model.

## Experiment Description

Implement activity as an optional multiplicative surface decorator; do not modify the existing emission kernel.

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
