# Physics of Electron Emission: Theory and Numerical Modeling

Follow an electron from an occupied state in a metal to a measurable tip current. For a first pass read parts I and II. For a simulation start with [the reports](../experiments/README.md) and follow their theory links.

[Notation and units](theory/appendices/notation.md) · [Detailed Murphy–Good derivation](theory/murphy-good.md) · [Spindt schematic and theory](theory/spindt.md) · [Roadmap](../ROADMAP.md)

## Part I. Quantum mechanics for emission

1. [Stationary states and flux](theory/foundations/stationary-states.md)
2. [Transmission through a rectangular barrier](theory/foundations/quantum-tunneling.md)
3. [From local decay to the WKB action](theory/foundations/wkb.md)
4. [A linear field and the triangular barrier](theory/foundations/triangular-barrier.md)

## Part II. Electron emission from metals

5. [Which electrons reach the surface?](theory/metals/free-electron-gas.md)
6. [The metal–vacuum energy reference](theory/metals/work-function.md)
7. [Counting incident states](theory/metals/electron-supply.md)
8. [The elementary Fowler–Nordheim equation](theory/metals/fowler-nordheim.md)
9. [How a conductor reshapes the barrier](theory/metals/schottky-nordheim.md)
10. [Why Murphy–Good changes both factors](theory/metals/murphy-good.md)
    - [10a. Curvature of the tunnelling barrier](theory/metals/curved-barrier.md)
    - [10b. Validity of the cold tangent-action current](theory/metals/energy-resolved-supply.md)
11. [One energy integral across emission regimes](theory/metals/thermal-field-emission.md)

## Part III. Electrostatics and emitter geometry

12. [From electrode voltage to extracting field](theory/electrostatics/laplace-equation.md)
    - [12a. Poisson’s equation and vacuum space charge](theory/electrostatics/poisson.md)
    - [12b. Coupling electrostatics to cold emission](theory/electrostatics/coupling.md)
    - [12c. Contact potential and series loss](theory/electrostatics/voltage-loss.md)
    - [12d. Vacuum space charge around a metallic tip](theory/electrostatics/tip-space-charge.md)
13. [Field enhancement and shape](theory/electrostatics/rounded-tip.md)
14. [Where the current originates](theory/electrostatics/surface-integration.md)

## Part IV. Numerical methods

15. [Quadrature for currents and actions](theory/numerical-methods/quadrature.md)
16. [Solving the axisymmetric field](theory/numerical-methods/finite-differences.md)
17. [Convergence and numerical range](theory/numerical-methods/convergence.md)

## Part V. Field emitter arrays

18. [From an isolated tip to a gated array](theory/arrays/spindt.md)

## Future chapters

- **VI. Semiconductors.** Band structure, effective mass, electron affinity, band bending, carrier supply, surface states, crystal faces and defects.
- **VII. Nanoscale emitters.** Dimensionality, confinement, carbon nanotube chirality, nanowires and quantum transport.

## Compact review and original reading list

## The Time-Independent Schrödinger Equation

At a planar metal–vacuum interface, if the potential depends only on the normal coordinate $x$, motion parallel to the surface separates from motion along the normal. The normal component of the wave function satisfies

$$
-\frac{\hbar^2}{2m_e}\psi''(x)+U(x)\psi(x)=E_n\psi(x).
$$

In the region where $U>E_n$, the solution contains a decaying component. A barrier of finite width allows a nonzero transmitted flux. The transmission coefficient $T$ is the ratio of transmitted to incident probability flux. In the WKB approximation, the leading contribution to $\ln T$ is

$$
\ln T \simeq -\frac{2}{\hbar}\int_{U>E_n}\sqrt{2m_e(U(x)-E_n)}\,dx,
$$

The integral is taken over the classically forbidden part of the barrier. For a rectangular barrier, the exact result can be obtained by matching the wave functions at the interfaces and compared with WKB in the large-action limit.

- [OpenStax, §7.3. The Schrödinger Equation](https://openstax.org/books/university-physics-volume-3/pages/7-3-the-schrodinger-equation)
- [OpenStax, §7.6. The Quantum Tunneling of Particles through Potential Barriers](https://openstax.org/books/university-physics-volume-3/pages/7-6-the-quantum-tunneling-of-particles-through-potential-barriers)

## Electrons in a Metal

The classical Drude–Lorentz model describes electrical conductivity in terms of drift and scattering. In the single-relaxation-time approximation, $\sigma=ne^2\tau/m_e$. The quantum Sommerfeld model describes state occupancy through Fermi–Dirac statistics and gives the incident electron flux at the surface across a range of normal energies. The work function $\phi=E_{\mathrm{vac}}-E_F$ sets the height of the vacuum barrier above the Fermi level in zero field. In the initial model, the metal is treated as an electron reservoir. The current is determined by the supply of electrons to the surface in the free-electron gas model and by their probability of tunneling through the barrier.

- [TU Delft, Open Solid State Notes. Drude model](https://solidstate.quantumtinkerer.tudelft.nl/3_drude_model/)
- [TU Delft, Open Solid State Notes. Sommerfeld model](https://solidstate.quantumtinkerer.tudelft.nl/4_sommerfeld_model/)

## The Elementary Fowler–Nordheim Equation

For an incident electron whose normal energy equals the Fermi energy, the first approximation to the barrier is $U-E_n=\phi-eFx$. With $\phi$ expressed in joules, the classically forbidden region extends from the surface to $x=\phi/(eF)$. Integrating gives the WKB exponent

$$
-\frac{4\sqrt{2m_e}}{3e\hbar}\frac{\phi^{3/2}}{F}.
$$

The current density accounts for the electron flux from all occupied states. In the cold limit for a planar triangular barrier, the elementary equation gives

$$
J = \frac{aF^2}{\phi}\exp\!\left(-\frac{b\phi^{3/2}}{F}\right).
$$

Use $\phi$ in eV, $F$ in V/m, and $J$ in A/m². In these units, $a\approx1.541434\times10^{-6}\ \mathrm{A\,eV\,V^{-2}}$ and $b\approx6.830890\times10^9\ \mathrm{V\,m^{-1}\,eV^{-3/2}}$. For a numerical check, plot $\ln(J/F^2)$ against $1/F$ using numerical values in these fixed units. At fixed $\phi$, the slope is $-b\phi^{3/2}$.

The Schottky–Nordheim barrier includes image-charge attraction, which lowers and rounds the barrier. The Murphy–Good model gives a more realistic description of emission. The triangular barrier serves as an educational example and a computational benchmark. The first release compares predictions for two tip geometries using the same model.

- [Fowler & Nordheim (1928), Electron Emission in Intense Electric Fields](https://doi.org/10.1098/rspa.1928.0091)
- [Murphy & Good (1956), Thermionic Emission, Field Emission, and the Transition Region](https://doi.org/10.1103/PhysRev.102.1464)
- [A Review of the Cold-Field Electron Cathode (2009), including work function and the Fowler–Nordheim equation](https://doi.org/10.1016/S1076-5670(09)59002-7)
- [Forbes, estimate of the triangular-barrier error and overview of refinements](https://arxiv.org/abs/1906.10277)

## Tip Geometry

On a curved surface, the field varies along the profile. The local barrier model takes $F(s)$ as input, allowing comparison of current density profiles $J(s)$ and total currents as the cone half-angle changes. Using the same apex radius fixes the local curvature at the apex, while the Laplace solution accounts for the emitter shape and anode position. The local planar approximation assumes that the tunneling barrier is narrow compared with the radii of curvature and with the distance over which the field changes appreciably along the surface normal.

- [Biswas et al., The cosine law of field enhancement factor variation: generic emitter shapes](https://arxiv.org/abs/1810.11830)
- [Biswas, The anode proximity effect for generic smooth field emitters](https://arxiv.org/abs/1811.10259)

## Related topics
- [From image charge to cold Murphy–Good emission](theory/murphy-good.md) — derive both correction factors and reproduce the tungsten apex calculation.

- [Spindt Field Emitter Arrays](theory/spindt.md) — gated field emission, dielectric polarization, surface charging and mutual electrostatic screening.
