# 6. The metal–vacuum energy reference

The zero-field vacuum level just outside a surface is $E_{\rm vac}=E_F+\phi$. An electron with normal energy $E_x$ therefore sees an initial height

$$
H=E_{\rm vac}-E_x=\phi+\varepsilon,\qquad \varepsilon=E_F-E_x.
$$

Shifting every energy by $-E_F$ leaves $H$ unchanged. In this shifted convention the vacuum potential energy is $\phi-eFx$ and the incident normal energy is $-\varepsilon$. Subtracting $E_F$ again would count the reference shift twice.

For the tungsten example, $\varepsilon=0.20$ eV gives $H=4.75$ eV. At 4 V/nm the triangular width increases from 1.1375 to 1.1875 nm. The work function itself has stayed fixed. Crystal face and adsorbates can change it, so each value represents a surface assumption.

## Work function, contact offset and active emitting fraction

For uniform electrodes under the terminal-voltage convention used in
[EV-05](../../../experiments/ev05/README.md), the vacuum voltage is
$V_{\rm vac}=V_{\rm app}-(\phi_a-\phi_c)/e-RI$. Thus raising the
cathode work function can raise the tunnelling barrier and increase
the extracting vacuum voltage simultaneously. A barrier-only sensitivity
holds the offset fixed; a coupled uniform-electrode scenario recomputes it.

The [EV-07 experiment](../../../experiments/ev07/README.md) distinguishes
a no-fit forward prediction from a diagnostic at the measured current.
At fixed measured current and its consistent circuit voltage, transport
a normalized emission profile and determine the required common
fraction of participating surface supply. That dimensionless factor
cannot identify a localized emitting area; nonuniform work function and
patch fields require additional boundary/interface information.

[Material definitions](../../../src/materials.f90) · [Compare metals at fixed geometry](../../../experiments/cap-sweep.md)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Which electrons reach the surface?](free-electron-gas.md) · [Next · Counting incident states](electron-supply.md)
