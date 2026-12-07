# Developer Guide

The planar-emitter CLI computes the current density from a field supplied by the caller. The geometry and electrostatic solver described in [Architecture](architecture.md) are planned stages. The derivation and model assumptions are in [Theory](theory.md).

## From CLI arguments to CSV

| Step | File | Responsibility |
| --- | --- | --- |
| Read and validate | [`app/main.f90`](../app/main.f90) | Read the extracting field `field_v_m` in V/m and the work function `work_function_ev` in eV. Reject non-finite inputs, a negative field, or a nonpositive work function. |
| Compute | [`src/emission.f90`](../src/emission.f90) | Call `log_current_density(field_v_m, work_function_ev)` to evaluate the elementary Fowler–Nordheim equation. The function returns the natural logarithm of the numerical value of the current density in A/m². |
| Write CSV | [`app/main.f90`](../app/main.f90) | Echo the two inputs and divide the computed logarithm by `log(10.0_real64)` for the third column, `log10_current_density_a_m2`. |

## Inside `log_current_density`

For numerical values in the units above, define the positive barrier exponent $G=b\phi^{3/2}/F$. The model gives

$$
J = \frac{aF^2}{\phi}\exp(-G), \qquad
\ln J = \ln a + 2\ln F - \ln\phi - G.
$$

1. Check that the inputs are finite and within the model's domain. A direct call with an invalid input returns NaN. At zero field, the model gives zero current and the function returns negative infinity.
2. Compute `log_field` and `log_work_function`. Compute `log_exponent = log(fn_b) + 1.5 * log_work_function - log_field`, which is $\ln G$.
3. Compare `log_exponent` with the logarithm of the largest representable value before evaluating `exp(log_exponent)`. The function returns negative infinity when the guard detects overflow.
4. Subtract the reconstructed $G$ from the logarithm of the prefactor. Keeping the result in log space allows the model to report very small currents even when evaluating $J$ directly would underflow.

The `pure elemental` declaration lets callers evaluate one pair of scalar inputs or pass an array of fields and a scalar work function. The array call applies the same calculation to each field.

## Worked example

Build the program using the commands in the [README](../README.md), then run

```bash
./build/field-emission-fortran 3.0e9 4.5
```

With $F=3.0\times10^9$ V/m and $\phi=4.5$ eV, the core calculation gives $\ln J\approx7.02112$. The CLI prints $\log_{10}J\approx3.04923$ in the third column. This corresponds to $J\approx1.12\times10^3$ A/m².
