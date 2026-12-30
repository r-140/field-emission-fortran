# 12a. Poisson’s equation and vacuum space charge

What changes when electrons spend appreciable time in the gap? Keep the electrode voltages fixed. Gauss’s law, $\nabla\cdot\mathbf D=\rho$, with $\mathbf D=-\epsilon\nabla V$ gives

$$
\nabla\cdot(\epsilon\nabla V)=-\rho.
$$

Here $V$ is potential in volts, $\rho$ is free volume charge in C/m³ and $\epsilon$ is absolute permittivity. In uniform vacuum this reduces to $\nabla^2V=-\rho/\epsilon_0$. An empty gap gives Laplace’s equation. A dielectric interface still requires matching the normal displacement even if both regions are charge free.

For plates at $V(0)=0$ and $V(d)=V_a>0$, a prescribed constant charge gives a useful test:

$$
V(x)=V_a x/d+\rho x(d-x)/(2\epsilon_0),\qquad
V'(0)=V_a/d+\rho d/(2\epsilon_0).
$$

Negative charge depresses the potential below the straight line and reduces the extracting slope. More generally, integrating twice gives

$$
V'(0)=V_a/d+\frac{1}{\epsilon_0}\int_0^d(1-x/d)\rho(x)\,dx .
$$

The same charge per unit area has a larger effect near the cathode. This is also where newly emitted electrons move most slowly.

## From current to charge

Assume a steady, collisionless, nonrelativistic planar beam with negligible injection energy, no reflection and monotone potential. Let $e>0$ and let $J$ denote the positive magnitude of electron current density. Conservation of energy and particle flux gives

$$
v=\sqrt{2eV/m_e},\quad J=env,\quad \rho=-J/v,\qquad
V''=\frac{J}{\epsilon_0}\sqrt{\frac{m_e}{2eV}}.
$$

At $V=0$ the point density diverges. Integrate over the first cell. With nonzero cathode slope $V\sim F_c x$, density scales as $x^{-1/2}$. At the limiting current it scales as $x^{-2/3}$. Both integrals are finite. Check convergence of the cell charge and cathode slope separately.

## Two independent benchmarks

Write $K=(J/\epsilon_0)\sqrt{m_e/(2e)}$. Multiplying by $2V'$ and integrating from the cathode yields

$$
(V')^2=F_c^2+4K\sqrt V,\qquad F_c=V'(0).
$$

Setting $F_c=0$ and integrating again gives the Child–Langmuir limit:

$$
V=V_a(x/d)^{4/3},\qquad
J_{CL}=\frac49\epsilon_0\sqrt{2e/m_e}\frac{V_a^{3/2}}{d^2}.
$$

Impose this flux to test transport. A cold metal law at zero field would emit zero current. For intermediate fields, integrate the positive square root across the gap. With $\theta=F_c/(V_a/d)$ the physical branch is

$$
j(\theta)=J/J_{CL}=\frac{2+(1-3\theta)\sqrt{1+3\theta}}4,\quad 0\le\theta\le1.
$$

It connects $j(0)=1$ to $j(1)=0$. Near unity use the equivalent expression $3(1-\theta)(1+\sqrt{1+3\theta})^2/[4(2+\sqrt{1+3\theta})]$ to avoid cancellation.

[Forbes (2008), exact planar field reduction](https://scixplorer.org/abs/2008JAP...104h4303F/abstract)


## Relativistic planar extension

For large vacuum voltage, the nonrelativistic speed formula can exceed
the speed of light. Keep the same steady, longitudinal, zero-injection-energy
assumptions, but use relativistic energy conservation. With $V_r=m_ec^2/e$
and $a=V/V_r$,

$$
p(V)=m_ec\sqrt{a(2+a)},\qquad
v(V)=c\frac{\sqrt{a(2+a)}}{1+a}.
$$

Since $d(\gamma m_ec^2)/dp=v$ and $d(\gamma m_ec^2)=e\,dV$,
$dV/v=dp/e$. Integrate the same Poisson equation $V''=J/(\epsilon_0 v)$:

$$
F(V)^2=F_c^2+\frac{2J}{\epsilon_0 e}p(V).
$$

For $F_L=V_a/d$, $U=V/V_a$, $\theta=F_c/F_L$,
$S=2Jp(V_a)/(\epsilon_0 eF_L^2)$ and
$h(U)=p(V_aU)/p(V_a)$, the voltage boundary condition is

$$
\int_0^1\frac{dU}{\sqrt{\theta^2+S h(U)}}=1.
$$

At low voltage $h(U)\to\sqrt U$, recovering the classical branch above.
For an imposed zero-cathode-field space-charge-limited current,
$S_{CL}=[\int_0^1 h(U)^{-1/2}dU]^2$.
As $V_a/V_r\to\infty$, $h(U)\to U$, so $S_{CL}\to4$ and
$J_{CL}\sim 2\epsilon_0 c V_a/d^2$. At the physical emission fixed point,
use $J=J_{\rm emission}(\theta F_L)$ rather than imposing $J_{CL}$.

In [MV-07](../../../experiments/mv07/README.md), the substitution $U=t^4$
regularizes the cathode endpoint. Separate adaptive quadrature verifies
gap length and the charge balance
$J\int_0^d dx/v=\epsilon_0(F_a-F_c)$. This is an ideal electrostatic
reference, not a practical high-voltage diode validation; finite geometry,
heating, breakdown, transverse dynamics and magnetic feedback are
not included.

[Contents](../../theory.md) · [Previous · Laplace](laplace-equation.md) · [Next · Cold emission](coupling.md)
