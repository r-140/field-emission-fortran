# 10a. Curvature of the tunnelling barrier

The surface-field calculation and the barrier calculation solve two different
problems. [Cold Murphy–Good](murphy-good.md) uses the local surface field F,
but approximates the potential along the normal by a linear function and the
image interaction by that of a conducting half-space. A very sharp emitter
can fail both assumptions even when its surface field has converged.

## External potential: an exactly solvable control

Consider a sphere of radius R held at a fixed potential of magnitude V relative
to infinity. At radial distance $R+x$ its potential magnitude is $VR/(R+x)$.
At the surface $F=V/R$. The electrostatic potential difference from surface to
point is therefore

$$
\Delta V(x)=\frac{Fx}{1+x/R}=Fx-F\frac{x^2}{R}+F\frac{x^3}{R^2}+\cdots.
$$

Here F is in V/nm, and x and R are in nm. For an electron the potential-energy
lowering in eV is numerically $\Delta V$ in volts. Unlike the linear field
approximation, the exact radial field is $F(x)=F/(1+x/R)^2$. At the same surface
field the potential drops more slowly, so the barrier is wider and its WKB
action generally increases. The expansion parameter is $x/R$, not merely R.
The exact spherical expression has no low-order truncation error and tends to
$Fx$ as $R\to\infty$ at fixed F.

## Image self-energy

For a point charge q at a distance $R+x$ from the center of a conducting sphere
held at fixed potential, the image charge has magnitude and position

$$
q'=-q\frac{R}{R+x},\qquad r'=\frac{R^2}{R+x}.
$$

The induced potential at the charge is multiplied by q/2, not q: it is the
polarization self-energy, not the interaction of two independent fixed charges.
Expressed in eV for an electron,

$$
U_{\mathrm{im,sph}}(x)=-\frac{Q}{x(1+x/(2R))},\qquad
Q=\frac{e^2}{16\pi\epsilon_0}=0.3599911\ \mathrm{eV\,nm}.
$$

This fixed-potential sphere is not an isolated neutral sphere with a fixed net
charge; the latter needs a compensating image contribution. Near the surface,
$U_{\mathrm{im,sph}}\to -Q/x$ in the planar limit. For finite R the attraction
is weaker than for a plane. The complete isolated-sphere Fermi-level barrier is

$$
H(x)=\phi-\frac{Fx}{1+x/R}-\frac{Q}{x(1+x/(2R))}.
$$

For a sphere facing an infinite grounded plane, separately reflect a unit
source charge in the sphere and plane, then reflect each image in the other
boundary, generating two alternating chains. The self-energy is the induced
potential at the source multiplied by half its charge. This solves the image
Green function of the full sphere and plane at fixed potentials in the series
limit. Using it near the spherical part of a sphere-on-cone cathode is a local
approximation; the flank is absent from that Green function. One cannot use an
axisymmetric ring charge as if it were the point electron away from the axis.

## WKB action and supply factor for a general barrier

Use the barrier relative to the Fermi level (eV) along the normal and two turning
points $x_1,x_2$ in nm satisfying $H(x)=0$. At an energy deficit $\varepsilon$
below the Fermi level, add $\varepsilon$ to H. Define

$$
G(\varepsilon)=g\int_{x_1(\varepsilon)}^{x_2(\varepsilon)}
\sqrt{H(x)+\varepsilon}\,dx,\quad
 g=\frac{2\sqrt{2m_e e}}{\hbar}\,10^{-9}=\frac32 b\,10^{-9}.
$$

The endpoint terms vanish when differentiating this action at regular turning
points. The energy derivative is

$$
G'(0)=\frac{g}{2}\int_{x_1}^{x_2}\frac{dx}{\sqrt{H(x)}}.
$$

The triangular barrier has $G'_{\mathrm{tri}}(0)=g\sqrt\phi/F$ with F in
V/nm. Define generalized correction factors

$$
v=\frac{G(0)}{b10^{-9}\phi^{3/2}/F},\qquad
t=\frac{F}{2\sqrt\phi}\int_{x_1}^{x_2}\frac{dx}{\sqrt{H(x)}}.
$$

With the same free-electron cold supply and tangent approximation as planar
Murphy–Good,

$$
J\simeq\frac{aF_{\mathrm{SI}}^2}{\phi t^2}\exp[-G(0)],
\qquad F_{\mathrm{SI}}=10^9 F.
$$

The normalized derivative t must be recomputed together with G. Merely changing
the exponent while keeping the planar prefactor would mix different supply
widths. Use $x=x_1+(x_2-x_1)\sin^2\theta$ to remove the integrable singularities
at both turning points before angular quadrature. Recover the planar MG action,
t and J in the flat limit.

## Applying the control to a nanogap

At each ring of the existing Laplace solution, use the actual potential along
the outward normal for $\Delta V(x)$, not a local spherical approximation to
the external field. Keep the work function, surface geometry, applied voltage,
ring area and material fixed. At the spherical cap compare planar image, exact
isolated-sphere image and sphere-plane image separately. The complete barrier
for the actual sphere-on-cone geometry would require its point-charge Green
function and possibly a non-normal tunnelling path. The current comparison in
[EV-04](../../../experiments/ev04/README.md) is a controlled approximation.

The classical image interaction is singular at the surface and ignores atomic
structure. The normal-path WKB and tangent-supply formula are not controlled
near a suppressed barrier or when G is small. [EV-04C](energy-resolved-supply.md) uses a
uniform transmission approximation and explicitly integrates the supply over
normal energies, separating these errors while preserving the original barrier. A small discretization error alone does not validate these
physical approximations.

- [Biswas and Ramachandran, *Curvature correction to the field emission current* (2018)](https://arxiv.org/abs/1807.11265)
- [Likharev, method of charge images for a sphere](https://phys.libretexts.org/Bookshelves/Electricity_and_Magnetism/Essential_Graduate_Physics_-_Classical_Electrodynamics_%28Likharev%29/02%3A_Charges_and_Conductors/2.12%3A_Charge_Images)
- [EV-04 experiment](../../../experiments/ev04/README.md)
