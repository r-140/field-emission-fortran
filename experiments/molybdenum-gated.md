# Gated Molybdenum Tips

## Planned comparison

How does the extraction gate affect the current reaching the collector? Compare collector current and gate leakage separately as gate voltage changes. The [current integrator](../src/cap_current.f90#L65) gives emitted cap current only. The [existing grid](../src/tip_grid.f90#L13) has no gate. A gate boundary and a model of electron collection are still needed.

## Source and limitations

[Design, Fabrication and Characterization of Molybdenum Field Emitter Arrays](https://doi.org/10.3390/mi8050162) reports measurements on Mo tips with an integrated extraction gate. Figure 5(c–d) gives measured current versus gate voltage and the corresponding Fowler–Nordheim representation.

For a future comparison, model the extraction gate and distinguish collected current from gate leakage. Use the measurement configuration in Figure 5 when setting the boundary conditions. Measurements from this paper are pending import.
