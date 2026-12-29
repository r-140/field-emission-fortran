# 10b. When does the cold Murphy–Good current approximation fail?

The cold Fowler–Nordheim and Murphy–Good equations compress the electron
energy integral into a prefactor and one tunnelling exponent. A small mesh
error in an electrostatic solver does not test either approximation. This
chapter separates the two errors at a fixed barrier shape and fixed local field.

## Cold free-electron supply

Take the Fermi level as zero and define the normal energy deficit
$\varepsilon=E_F-E_n\geq 0$ in eV. For a free-electron band at zero temperature,
the allowed transverse states contribute a factor proportional to
$\varepsilon$. With a finite assumed occupied-band span $B$,

$$
J=Z\int_0^B\varepsilon D(\varepsilon)\,d\varepsilon,\qquad
Z=a(3b/2)^2.
$$

Here $D$ is the normal transmission probability, $Z$ is in A/(m² eV²),
and $a,b$ are the elementary FN constants in SI field units. The expression
assumes a free-electron supply and a locally normal, separable barrier. For the
EV-04C numerical comparison use $B=10$ eV as a model parameter and repeat at
5 eV; these are not measured material-specific band parameters.

For the Fermi-level barrier $H(x)=U(x)-E_F$ in eV, a larger energy deficit
shifts the same barrier upwards. The two turning points move:

$$
G(\varepsilon)=\frac{2\sqrt{2m_e}}{\hbar}
\int_{x_1(\varepsilon)}^{x_2(\varepsilon)}
\sqrt{H(x)+\varepsilon}\,dx.
$$

The prefactor in this equation assumes energies in joules and positions in
metres. In the eV/nm convention of [EV-04](curved-barrier.md), replace it by
$k=3b\,10^{-9}/2$. Recompute both roots and the action at every energy; do
not merely use a local field evaluated at the new turning point.

## Two separate approximations

The cold tangent-action approximation replaces the complete function by

$$
G(\varepsilon)\simeq G_0+s\varepsilon,\qquad
s=\left.\frac{dG}{d\varepsilon}\right|_0>0 .
$$

With $D_{\exp}=\exp(-G)$, and an integral extended to infinity, this yields
$J_{\mathrm{MG}}=Z\exp(-G_0)/s^2$. For a planar SN barrier this is the usual
zero-temperature Murphy–Good current; for a curved barrier it is its
generalized tangent-action counterpart. The finite-band tangent integral
differs slightly from this analytical expression.

Near the top of a smooth barrier the leading exponential approximation to
transmission also becomes unreliable. Use the Kemble form as a separate
semiclassical approximation,

$$
D_K=\frac{1}{1+\exp G}.
$$

It gives $1/2$ at $G=0$, unlike $D_{\exp}=1$; it approaches $\exp(-G)$ for
large positive action. The exponential overestimates this transmission
by a relative factor $\exp(-G)$, independent of supply, at a single energy.
This does **not** make $G$ a sufficient accuracy criterion for the integrated
current. Even large $G_0$ does not ensure a linear action across the occupied
normal energies contributing to emission.

Use the same finite $B$, geometry and barrier for four numerical integrals:

| | Leading WKB exponential | Kemble |
| --- | --- | --- |
| Tangent action | $J_{L,E}$ | $J_{L,K}$ |
| Recomputed action | $J_{N,E}$ | $J_{N,K}$ |

EV-04C uses $J_{N,K}$ as a **numerical semiclassical reference**, not an exact
quantum-mechanical current. Measure the signed relative error of the analytical
MG law, $J_{\mathrm{MG}}/J_{N,K}-1$. Isolate the transmission-form effect at
fixed nonlinear action by $J_{N,E}/J_{N,K}-1$, and the tangent-action effect at
fixed Kemble form by $J_{L,K}/J_{N,K}-1$. The last two effects do not simply add:
the two substitutions interact, and the analytical tangent integral has an
infinite rather than a finite supply span.

## Numerically stable integration and the domain

Let $u=s\varepsilon$; the four integrals normalized to $J_{\mathrm{MG}}$ are
integrals of $u\exp[-(G(u/s)-G_0)]$ or $u\exp(-u)$, with the corresponding
Kemble factor $1/[1+\exp(-G)]$ if used. This avoids exponentiating a very large
positive action or underflowing the Fermi-level transmission. The forbidden
interval is integrated with the sin² angular transform described in EV-04.
Planar SN uses the same independent analytical-root angular quadrature as
EV-03, with barrier height $\phi+\varepsilon$.

Finite energy quadrature is stopped early only if the omitted tail is bounded.
If the forbidden interval persists and the action is nondecreasing as the
energy deficit increases, then above a resolved endpoint $u_c$ the normalized
exponential integral is bounded by

$$
\frac{(sB)^2-u_c^2}{2}\exp[G_0-G(u_c/s)].
$$

The Kemble tail cannot exceed this bound. Require the bound relative to the
resolved nonlinear Kemble integral to be at most $10^{-6}$. The tangent
integrals are evaluated independently up to $\min(sB,32)$, where the omitted
infinite tangent integral beyond 32 is below $5\times10^{-13}$. No continuation
of the numerical BEM potential is used to locate missing turning points.
The bound assumes the same monotone-action barrier persists; it does not
cover additional scattering channels or resonances. Reject domains with an
unresolved tail and barriers lacking the required Fermi-level turning points.
Above barrier suppression the current requires a different treatment.

## Exact control barriers versus the real cathode

The inverted parabola has an exact Hill–Wheeler transmission equal to the
Kemble form for its classical action. This supplies a useful limiting check;
at $G_0=0$ and infinite band the tangent Kemble supply divided by the tangent
exponential supply is $\pi^2/12$.

A different control is the repulsive smooth barrier
$V(x)=V_0\operatorname{sech}^2(x/d)$ with incoming normal energy $0<E\leq V_0$.
With energies in eV and $d$ in nm, $k=3b\,10^{-9}/2$, define
$\lambda=(kd/2)^2 V_0$. Its classical action is
$G=\pi kd(\sqrt{V_0}-\sqrt E)$. The exact transmission is

$$
D=\frac{\sinh^2(\pi kd\sqrt E/2)}
{\sinh^2(\pi kd\sqrt E/2)+C},\quad
C=\begin{cases}
\cosh^2[\pi\sqrt{4\lambda-1}/2],&\lambda\geq1/4,\\
\cos^2[\pi\sqrt{1-4\lambda}/2],&\lambda<1/4.
\end{cases}
$$

The tests also independently integrate the stationary Schrödinger equation
and extract the incoming amplitude from plane-wave asymptotes. Kemble need
not equal the exact transmission for this barrier, particularly if it is
narrow. Neither control is the actual metal–vacuum–anode scattering problem.
The singular classical image potential, microscopic matching to the electron
reservoir, emission away from the normal, and the full cathode image Green
function require further physical modeling.

- [Murphy & Good (1956), *Thermionic Emission, Field Emission, and the Transition Region*](https://doi.org/10.1103/PhysRev.102.1464)
- [Biswas & Ramachandran (2023), numerical energy integration and curvature effects](https://arxiv.org/abs/2301.11545)
- [EV-04C experiment and numerical accuracy map](../../../experiments/ev04c/README.md)
