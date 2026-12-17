# Parallel-plate reference

Theory · [From electrode voltage to extracting field](../docs/theory/electrostatics/laplace-equation.md)

## Problem statement

Can we recover a known field before introducing tip curvature?

## Objective

Verify inverse gap scaling and the conversion from millimetres to metres.

## Theory

With no space charge, $V(z)=Uz/d$ between ideal plates at 0 and $U$. The field magnitude is $F=U/d$.

## Experimental design

Hold the bias at 1000 V. Run from the repository root for three gaps.

```bash
bash scripts/experiment.sh plates
```

## Implementation

The [example](../example/parallel_plates.f90) converts millimeters to meters and calls [electric_field](../src/parallel_plates.f90), covered by [parameterized tests](../test/test_parallel_plates.f90). The [numerical test](../test/test_laplace.f90) independently checks the linear solution of the [axisymmetric solver](../src/laplace.f90).

## Assumptions and trade-offs

Infinite plates exclude edge effects. The analytical driver does not exercise solver convergence.

## Results

| Gap (mm) | Exact field (MV/m) |
| ---: | ---: |
| 0.1 | 10 |
| 0.5 | 2 |
| 1.0 | 1 |

## Conclusion

Doubling the gap from 0.5 to 1 mm halves the field. This exact solution provides the baseline for measuring tip enhancement.
