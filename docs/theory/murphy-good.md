# From image charge to cold Murphy–Good emission

Why can the same tungsten tip at the same voltage give two very different predictions for the current? The Laplace solution fixes the local field. The barrier model then determines how electrons respond to that field.

At the pole of our 100 nm tip, image attraction reduces the tunneling exponent from 56.25 to 49.60. The predicted **local current density increases by a factor of about 743**. This chapter derives that number. The corresponding change in integrated current is investigated in the [controlled surface comparison](../../experiments/mv04/README.md).

![Triangular and Schottky–Nordheim barriers for the tungsten pole, with a close-up of the inner turning point](figures/murphy-good.svg)

*The horizontal line is the Fermi level. The shaded region is classically forbidden for an electron whose normal energy reaches that level. Its geometric area is not the WKB action. The action integrates the square root of the energy difference.*

## 1. Which field enters the barrier?

Let $x$ increase along the outward surface normal into vacuum, measured from the ideal image plane. Let $F>0$ denote the magnitude of the extracting field and $e>0$ the elementary charge. The electric field points into the metal. The force on an electron points outwards. Over a short tunneling distance, take $F$ to be constant.

Use the Fermi level as the zero of energy. Write $\Phi$ for the work function in joules and $\phi$ for its numerical value in eV. In SI units the elementary triangular barrier and its outer turning point are

$$
U_{\mathrm{ET}}(x)=\Phi-eFx,\qquad x_0=\frac{\Phi}{eF}.
$$

The [normal field reconstruction](../../src/normal_field.f90) supplies $F$ from the macroscopic vacuum potential. Image attraction describes the response of the conductor to an individual escaping electron. We include it in the electron energy below, once.

## 2. Image force and the factor of two

An electron at $x$ induces positive surface charge. Outside a locally flat ideal conductor, its induced field is equivalent to that of a charge $+e$ at $-x$. Their separation is $2x$, so the force on the electron is

$$
\mathcal F_{\mathrm{im}}=-\frac{e^2}{4\pi\varepsilon_0(2x)^2}
=-\frac{C}{x^2},\qquad C=\frac{e^2}{16\pi\varepsilon_0}.
$$

Integrate the force with the image contribution set to zero at infinity:

$$
U_{\mathrm{im}}(x)=-\int_\infty^x \mathcal F_{\mathrm{im}}(s)\,ds=-\frac{C}{x}.
$$

Treating the image as a second independent charge would give twice this energy. The induced charge rearranges as the electron moves. Integrating the force on the real electron accounts for this rearrangement.

The resulting **Schottky–Nordheim (SN) barrier** is

$$
\boxed{U_{\mathrm{SN}}(x)=\Phi-eFx-C/x.}
$$

How can a force toward the metal enhance escape? Attraction makes the electron energy lower than in the triangular model at every positive $x$. The slope near the metal opposes escape, yet the electron tunnels through a lower and narrower forbidden region. The divergence at the image plane is a limitation of classical electrostatics on atomic scales.

For plotting only, use $x$ in nm, $F$ in V/nm and energy in eV. Then $U_{\mathrm{SN}}=\phi-Fx-Q/x$ with $Q\simeq0.35999114$ eV nm. Convert the field back to V/m for the project emission constants.

## 3. Barrier maximum and turning points

At the maximum, $dU/dx=-eF+C/x^2=0$. Hence

$$
x_m=\sqrt{C/(eF)},\qquad U_{\max}=\Phi-\Delta\Phi,\qquad
\Delta\Phi=2\sqrt{CeF}=\sqrt{\frac{e^3 F}{4\pi\varepsilon_0}}.
$$

This is Schottky lowering. The zero-field work function remains a material input. Define the scaled field and the reference field by

$$
f=\left(\frac{\Delta\Phi}{\Phi}\right)^2=\frac{F}{F_R},
\qquad F_R=\frac{4\pi\varepsilon_0\Phi^2}{e^3}.
$$

Some references use $y=\sqrt f$. Check the argument before differentiating a tabulated function. For $0<f<1$, solving $U_{\mathrm{SN}}=0$ gives

$$
x_{1,2}=\frac{\Phi}{2eF}\left(1\mp\sqrt{1-f}\right),\qquad
x_2-x_1=x_0\sqrt{1-f}.
$$

For small $f$, evaluate $x_1=x_0 f/[2(1+\sqrt{1-f})]$ to avoid cancellation. At $f=1$ the turning points merge. The deep-tunneling approximation loses accuracy as the barrier top approaches the electron energy.

## 4. First correction: the tunneling action

For a sufficiently opaque barrier the WKB transmission probability is $D\simeq\exp(-G)$. At the Fermi level the dimensionless exponent is

$$
G=\frac{2\sqrt{2m_e}}{\hbar}\int_{x_1}^{x_2}\sqrt{U(x)}\,dx.
$$

The [triangular-barrier test](../../test/test_triangular_barrier.f90) checks the elementary integral:

$$
G_{\mathrm{ET}}=\frac{2\sqrt{2m_e}}{\hbar}\int_0^{x_0}\sqrt{\Phi-eFx}\,dx
=\frac{4\sqrt{2m_e}}{3e\hbar}\frac{\Phi^{3/2}}{F}.
$$

Set $u=x/x_0$ and $q(u)=U_{\mathrm{SN}}/\Phi=1-u-f/(4u)$. The roots are $u_{1,2}=(1\mp\sqrt{1-f})/2$. Dividing the SN integral by the elementary integral gives

$$
\boxed{v(f)=\frac{G_{\mathrm{SN}}}{G_{\mathrm{ET}}}
=\frac32\int_{u_1}^{u_2}\sqrt{q(u)}\,du.}
$$

The normalization follows from $\int_0^1\sqrt{1-u}\,du=2/3$. Thus $v(0)=1$ by continuity, and $v$ tends to zero as the turning points merge.

**Why not replace the work function with the lowered maximum?** For our tip that substitution gives an exponent of 33.92 instead of 49.60. It replaces the whole profile with a much shorter triangle. The maximum alone does not determine the action.

## 5. Second correction: the electron supply

At zero temperature the occupied states of a free-electron metal fill the Fermi sphere. For a fixed normal kinetic energy $E_n$, measured from the band bottom, the allowed transverse states form a disk with area proportional to $E_F-E_n$. Counting both spins and weighting by the incident normal velocity gives

$$
J=\frac{4\pi m_e e}{h^3}\int_0^{E_F}(E_F-E_n)D(E_n)\,dE_n.
$$

Here $h$ is Planck's constant. Put $\epsilon=E_F-E_n$. For this electron the barrier height parameter is $H=\Phi+\epsilon$. At fixed $F$ expand the action about the Fermi level:

$$
G(\Phi+\epsilon)\simeq G(\Phi)+\alpha\epsilon,\qquad
\alpha=\left.\frac{\partial G}{\partial H}\right|_{H=\Phi,F}.
$$

If the contributing energy width $1/\alpha$ is small compared with $E_F$, extend the upper integration limit to infinity. The supply integral explains the **inverse square** in the prefactor:

$$
J\simeq\frac{4\pi m_e e}{h^3}e^{-G(\Phi)}
\int_0^\infty\epsilon e^{-\alpha\epsilon}\,d\epsilon
=\frac{4\pi m_e e}{h^3}\frac{e^{-G(\Phi)}}{\alpha^2}.
$$

Write $b_{\mathrm{SI}}=4\sqrt{2m_e}/(3e\hbar)$. For the SN barrier, both the explicit height and the argument of $v$ depend on $H$:

$$
G(H)=\frac{b_{\mathrm{SI}}}{F}H^{3/2}v(f),\qquad
f=\frac{4CeF}{H^2},\qquad \frac{df}{dH}=-\frac{2f}{H}.
$$

Applying the chain rule gives

$$
\frac{\partial G}{\partial H}
=\frac{3b_{\mathrm{SI}}\sqrt H}{2F}
\underbrace{\left[v(f)-\frac43 f\frac{dv}{df}\right]}_{t(f)}.
$$

The factor $t$ is the ratio of the two action derivatives. The energy integral therefore multiplies the elementary prefactor by $t^{-2}$. Both corrections come from the same barrier.

## 6. Cold Murphy–Good equation

Return to the [project constants](../../src/emission.f90) with $F$ in V/m, $\phi$ in eV and $J$ in A/m². Use $A=1.541434\times10^{-6}$ and $B=6.830890\times10^9$ in these units.

$$
J_{\mathrm{FN}}=\frac{AF^2}{\phi}\exp(-G_{\mathrm{ET}}),\qquad
G_{\mathrm{ET}}=B\phi^{3/2}/F.
$$

$$
\boxed{J_{\mathrm{MG}}=\frac{AF^2}{\phi\,t(f)^2}
\exp[-v(f)G_{\mathrm{ET}}].}
$$

For comparing predictions at the same point, subtract log densities before exponentiating:

$$
\ln(J_{\mathrm{MG}}/J_{\mathrm{FN}})=(1-v)G_{\mathrm{ET}}-2\ln t.
$$

Setting both correction factors to one recovers the elementary equation. At zero field set the current to zero directly. For $f\geq1$ the present two-turning-point calculation does not apply.

### 6.1. Where the two derivations diverge

Here **FN** means the elementary equation for an exactly triangular barrier. The wider Fowler–Nordheim family also includes image-corrected equations. We keep the same metal, local field and zero-temperature population of incident electrons throughout. Only the potential energy in vacuum changes.

Read down either column to follow one derivation, or across a row to isolate a correction. Write $G_0=G_{\mathrm{ET}}$, $\alpha_0=3G_0/(2\Phi)$ and $P=AF^2/\phi$. The energy width $d=1/\alpha$ measures how far below the Fermi level electrons can contribute appreciably.

| Step | Elementary FN | Cold MG |
|:---|:---|:---|
| Energy in vacuum | $\Phi-eFx$ | $\Phi-eFx-C/x$ |
| Forbidden interval | $0$ to $x_0$ | $x_1$ to $x_2$ |
| Width | $x_0$ | $x_0\sqrt{1-f}$ |
| WKB exponent | $G_0$ | $vG_0$ |
| Transmission at $E_F$ | $e^{-G_0}$ | $e^{-vG_0}$ |
| Energy derivative | $\alpha_0$ | $t\alpha_0$ |
| Energy width | $1/\alpha_0$ | $1/(t\alpha_0)$ |
| Current density | $P e^{-G_0}$ | $(P/t^2)e^{-vG_0}$ |

**Why the exponential changes.** In the triangle the inner boundary is the metal surface. Image attraction moves the inner turning point into vacuum and brings the outer one closer. It also lowers the barrier throughout the remaining interval. At the tungsten pole in section 8 the width shrinks by only 4.2%, yet the action falls by 11.8%. An electron at the Fermi level gains a factor of $\exp(56.25204-49.60276)\simeq772$ in transmission.

**Why changing the exponent alone is insufficient.** For the triangle, differentiating $H^{3/2}$ gives the entire energy dependence. For the rounded barrier the shape changes with $H$ even at fixed field. Compare the linear terms for an electron with normal energy deficit $\epsilon$:

$$
G_{\mathrm{ET}}(\Phi+\epsilon)\simeq G_0+\alpha_0\epsilon,
$$

$$
G_{\mathrm{SN}}(\Phi+\epsilon)\simeq vG_0+
\left(v-\frac43 f v'(f)\right)\alpha_0\epsilon.
$$

Freezing $v$ at its Fermi-level value would predict $d_{\mathrm{MG}}/d_{\mathrm{FN}}=1/v>1$. Including the derivative gives $1/t\simeq0.981$ here. Even the **direction** of the width change would be wrong. The same supply integral in section 5 weights this width quadratically.

| Calculation at the pole | Density (A/m²) | Relative to FN |
|:---|---:|---:|
| Elementary FN | 1.749 × 10⁻¹³ | 1 |
| Change only the Fermi-level transmission | 1.350 × 10⁻¹⁰ | 772.22 |
| Include the energy width as well | 1.299 × 10⁻¹⁰ | 743.14 |

The middle row isolates one effect for comparison. It is an intermediate calculation.

### 6.2. Can a straight FN plot distinguish the models?

Take $X=1/F$ and $Y=\ln[(J/F^2)/(A/\phi)]$ at fixed work function. The normalization makes the logarithm dimensionless and shifts only the vertical origin. With $K=B\phi^{3/2}$ the two predictions are

$$
Y_{\mathrm{FN}}=-KX,\qquad
Y_{\mathrm{MG}}=-KXv(f)-2\ln t(f).
$$

The elementary model predicts a straight line of slope $-K$. Since $f$ is proportional to $1/X$, the local MG slope is

$$
\frac{dY_{\mathrm{MG}}}{dX}
=-K[v(f)-fv'(f)]+\frac{2f}{X}\frac{t'(f)}{t(f)}.
$$

For the exponential term alone, the slope relative to FN is $v-fv'=(v+3t)/4\simeq0.985$ at the pole. The last term above accounts for the field dependence of the prefactor. The **vertical separation** of the full curves at that same field is $\ln(743.14)\simeq6.61$. A short field sweep can therefore look nearly linear while the elementary model severely underestimates the absolute density. If the local field is independently known, compare the vertical position as well as the slope.

## 7. Numerical evaluation without endpoint singularities

Differentiating the action integral with respect to $H$ gives another way to compute $t$. The integrand of the original action vanishes at both moving endpoints, so the endpoint terms vanish:

$$
t(f)=\frac12\int_{u_1}^{u_2}\frac{du}{\sqrt{q(u)}}.
$$

For quadrature put $a=\sqrt{1-f}$ and $u=(1+a\cos\theta)/2$. Since $q(u)=(u-u_1)(u_2-u)/u$, the endpoint singularities cancel against the Jacobian. Reversing the integration limits gives

$$
v(f)=\frac{3(1-f)}{8}\int_0^\pi\frac{\sin^2\theta}{\sqrt{u}}\,d\theta,
\qquad t(f)=\frac12\int_0^\pi\sqrt{u}\,d\theta.
$$

These integrals provide a reference for the convenient approximations

$$
v(f)\approx1-f+\frac f6\ln f,\qquad
t(f)\approx1+\frac f9-\frac f{18}\ln f.
$$

The second expression follows by differentiating the first. Check the resulting current as well as each factor. An error in $v$ is multiplied by the large elementary exponent in log space.

## 8. Worked example: the tungsten pole

Take the [72-cell corrected pole field](../../experiments/cap-convergence/reference.csv), $F=1.1785720493543\times10^9$ V/m, and the [uniform tungsten work function](../../src/materials.f90), $\phi=4.55$ eV. The values below use midpoint quadrature with 10,000 angular intervals and $Q=0.35999113696$ eV nm.

| Quantity | Elementary FN | Cold MG |
| --- | ---: | ---: |
| Inner boundary (nm) | 0 | 0.08081 |
| Outer boundary (nm) | 3.86060 | 3.77979 |
| Barrier width (nm) | 3.86060 | 3.69898 |
| Maximum above Fermi level (eV) | 4.550 | 3.24727 |
| WKB exponent | 56.25204 | 49.60276 |
| Pole current density (A/m²) | 1.74854 × 10⁻¹³ | 1.29941 × 10⁻¹⁰ |

The maximum occurs at 0.55267 nm. With $f=0.0819757$, quadrature gives $v=0.88179494$ and $t=1.01938099$. The transmission gain is about 772.22. The supply correction reduces it slightly:

$$
\frac{J_{\mathrm{MG}}}{J_{\mathrm{FN}}}\simeq772.22\times0.96234\simeq743.14.
$$

**From pole to surface** At each [surface ring](../../src/cap_current.f90), the field and hence the local enhancement differ. The total current ratio is an FN-current-weighted average of the local ratios:

$$
\frac{I_{\mathrm{MG}}}{I_{\mathrm{FN}}}=
\frac{\int (J_{\mathrm{MG}}/J_{\mathrm{FN}})\,J_{\mathrm{FN}}\,2\pi r\,ds}
{\int J_{\mathrm{FN}}\,2\pi r\,ds}.
$$

The [surface comparison](../../experiments/murphy-good/README.md) gives a total gain of 753.94 on the 72-cell grid. Both laws use the same Laplace solution and ring coordinates. The curvature correction used to recover the surface field does not account for curvature of the microscopic tunneling barrier. The latter remains a separate approximation, as do finite temperature and space charge.

## Reading

- [Murphy and Good (1956), Thermionic Emission, Field Emission, and the Transition Region](https://doi.org/10.1103/PhysRev.102.1464) develops the emission theory across temperature regimes.
- [Forbes (2019), The Murphy–Good plot](https://pmc.ncbi.nlm.nih.gov/articles/PMC6936271/) gives the modern scaled-field notation in equations 1.1 and 1.2.
- [Tutorial: The equations of electron emission and their evaluation](https://pubs.aip.org/aip/jap/article/135/11/111101/3278236/Tutorial-The-equations-of-electron-emission-and) compares evaluation methods and notation.

[Return to the textbook](../theory.md)
