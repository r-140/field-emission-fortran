# Rounded-tip electrostatics

Theory · [Field enhancement and shape](../docs/theory/electrostatics/rounded-tip.md) · [Solving the axisymmetric field](../docs/theory/numerical-methods/finite-differences.md)

## Problem statement

How much does the numerical representation of the tip affect the apex field?

## Objective

Separate the effects of grid spacing, outer radius and metal boundary treatment.

## Theory

Solve $\nabla^2 V=0$ in vacuum. Enhancement is $\beta=F_{\rm apex}/(U/H)$, where $H$ is the cathode-to-anode distance, including the tip height.

## Experimental design

1. [Refine the mesh](../example/tip_laplace.f90) at outer radius 800 nm. Compare 8, 16, 24 and 32 cells per apex radius.
2. [Move the outer boundary](../example/tip_laplace.f90) at 16 cells per radius. Compare the 800 nm row with the final two rows at 1200 and 1600 nm. These last rows do not belong to the refinement series.
3. Compare identical rows between modes. The staircase grounds grid nodes inside the metal. The [intersection stencil](../src/tip_grid.f90) also uses distances to the curved boundary. A small change on refinement alone cannot rule out a boundary bias.

```bash
bash scripts/experiment.sh staircase
bash scripts/experiment.sh intersections
```

## Implementation

The [grid builder](../src/tip_grid.f90) grounds the metal and estimates the axial derivative at the pole after the [Laplace solve](../src/laplace.f90). The [parameters](../src/experiment_parameters.f90) set 100 V across 600 nm with a 400 nm tip and 100 nm apex radius.

## Assumptions and trade-offs

The outer boundary is artificial. Moving it at one resolution tests domain sensitivity only at that spacing.

## Results

The [reference comparison](../docs/architecture.md#rounded-tip-apex-field-experiment) uses the finer field as denominator.

| Boundary | Field at 32 cells per radius (GV/m) | Absolute relative change from 24 to 32 |
| --- | ---: | ---: |
| Staircase | 1.999 | 1.86% |
| Intersections | 1.176 | 0.19% |

## Conclusion

Only the intersection stencil meets the 1% criterion for this pair. Check [integrated current](cap-laplace/README.md) independently.
