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

## Spatial variation and patch fields

A connected metal has a common electrochemical Fermi level in equilibrium.
Different surface orientations or surface dipoles can nevertheless shift
the local vacuum level. A spatial work function $\phi(s)$ therefore also
creates an electrostatic patch field in vacuum; see
[Forbes, Field electron emission theory](https://doi.org/10.1109/VMNEYR.2016.7880403).

Choose a cathode reference work function $\phi_0$. With work functions
expressed numerically in eV and electrostatic drops in volts, define
$D=\phi_0-U_{\rm vac}$, where $U_{\rm vac}$ is the electron vacuum energy
relative to the cathode Fermi level. On the vacuum side of the emitter
the Dirichlet condition is $D(s)=-(\phi(s)-\phi_0)$; at the anode
$D=V_{\rm app}-(\phi_a-\phi_0)-RI$ in the EV-05 convention.
The barrier along an outward normal is

$$
H_s(x)=\phi(s)-[D(s+x\mathbf n)-D(s)]+U_{\rm image}(x).
$$

The local potential difference is essential: using the local work
function and a drop referenced to a different surface point would count
the offset twice. In a single-layer BEM, a nonconstant vacuum-side
Dirichlet boundary also means that the single-layer density alone
is not the exterior normal field; evaluate the vacuum-side derivative.

[EV-07D](../../../experiments/ev07d/README.md) compares a local-barrier-only
ablation with this electrostatic boundary response, using equal-area-mean
synthetic profiles. The patch dipole layer is an effective
continuum boundary, not a microscopic surface calculation.

[Material definitions](../../../src/materials.f90) · [Compare metals at fixed geometry](../../../experiments/cap-sweep.md)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Which electrons reach the surface?](free-electron-gas.md) · [Next · Counting incident states](electron-supply.md)
