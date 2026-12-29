# EV-07B — Crystallographic orientation

## Problem Definition

Study how orientation of a tungsten single crystal relative to the tip axis changes the local work-function map and emission distribution.

![Crystallographic orientation: conceptual schematic](figures/crystal-surface.svg)

*Original conceptual illustration. Not a micrograph, measured emission map, or numerical result.*

## Goal

Rotate a crystal reference frame while holding macroscopic tip geometry and external boundary conditions fixed. Compare angular maps and integrated current.

## Short Theory

Use $\Phi(\mathbf r)=\Phi(\hat{\mathbf n}(\mathbf r),R_{\rm crystal})$ with documented interpolation/lookup and symmetry assumptions.

## Experiment Description

Implement a configurable orientation-to-work-function mapping, initially with synthetic test values; replace them only with cited tungsten facet data.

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
