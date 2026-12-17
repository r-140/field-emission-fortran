# Gated Molybdenum Tips (planned)

Theory · [From an isolated tip to a gated array](../docs/theory/arrays/spindt.md)

## Problem statement

How does the extraction gate affect the current reaching the collector?

## Objective

Compare collector current and gate leakage separately as gate voltage changes.

## Theory

The gate changes the surface field and can intercept electrons. The surface integral predicts emission, while the collector measures only the charge that reaches it.

## Experimental design

[Design, Fabrication and Characterization of Molybdenum Field Emitter Arrays](https://doi.org/10.3390/mi8050162) reports measurements on Mo tips with an integrated extraction gate. Figure 5(c–d) gives measured current versus gate voltage and the corresponding Fowler–Nordheim representation.

For a future comparison, model the extraction gate and distinguish collected current from gate leakage. Use the measurement configuration in Figure 5 when setting the boundary conditions.

## Implementation

The [current integrator](../src/cap_current.f90) gives emitted cap current only. The [existing grid](../src/tip_grid.f90) has no gate. A gate boundary and a model of electron collection are still needed.

## Assumptions and trade-offs

Keep the collector bias and device geometry consistent with the measurement. Gate leakage may include contributions unrelated to electron interception.

## Results

Measurements are pending import. No model–data comparison is available yet.

## Conclusion

Open question. Can the same gate geometry explain the collector current and gate current separately?
