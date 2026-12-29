# EV-07D — Parameter identifiability

## Problem Definition

Test whether work function and active area can be inferred separately from I–V data.

![Parameter identifiability: conceptual schematic](figures/parameter-identifiability.svg)

*Original conceptual illustration. Not a micrograph, measured emission map, or numerical result.*

## Goal

Generate synthetic observations across multiple voltages and gaps; fit work function and activity jointly, evaluate parameter correlations and out-of-sample prediction.

## Short Theory

Compare likelihood or residual landscapes in $(\Phi,a)$ and report sensitivity/Jacobian conditioning. Coincident curves in the figure are illustrative, not computed results.

## Experiment Description

Use held-out voltages and gaps, noise sensitivity and multiple initializations; never claim unique identification from a single I–V curve without evidence.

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
