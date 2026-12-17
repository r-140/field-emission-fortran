# 11. One energy integral across emission regimes

At finite temperature the edge of the occupied sphere broadens. Integrate the occupation over transverse energy before calculating transmission. Using joules, $K=4\pi me/h^3$ and the band bottom as zero,

$$
N(E_x,T)=K\int_0^\infty n(E_x+E_\parallel,T)\,dE_\parallel
=Kk_BT\ln[1+e^{(\mu-E_x)/(k_BT)}].
$$

Then $J=\int_0^\infty N(E_x,T)\mathcal D(E_x,F)\,dE_x$. As $T\to0$, $N\to K\max(E_F-E_x,0)$, recovering chapter 7.

## Near the Fermi level

Set $p=k_BT/d_F$ and linearize the action about $\mu\simeq E_F$. Extend the lower energy limit well below the contributing region. Integrating by parts and setting $y=\exp[(E_x-\mu)/(k_BT)]$ gives

$$
\frac{J(T)}{J(0)}\simeq p\int_0^\infty\frac{y^{p-1}}{1+y}\,dy
=\frac{\pi p}{\sin(\pi p)}.
$$

The integral converges for $0<p<1$. Physical accuracy also requires a nearly linear action throughout the occupied emission window. With $d_F=0.1742$ eV and $T=300$ K, $p\approx0.148$ and the correction is about 1.037. The pole at one signals breakdown of this expansion.

## Across the barrier top

Thermally excited states below the top tunnel through a thinner barrier. Above it, transmission approaches unity at high energy. In the crossover, integrate the supply against a transmission model valid near and above the maximum. Deep-tunneling WKB alone is insufficient.

For a sharp transmission step at $E_{\rm top}$ well above $\mu$, the Boltzmann tail gives $N\simeq Kk_BT\exp[(\mu-E_x)/(k_BT)]$. Integration above the step yields

$$
J\simeq Kk_B^2T^2\exp[-(\phi-\Delta)/(k_BT)]
$$

when $E_{\rm top}-\mu=\phi-\Delta$. This is the free-electron Richardson–Schottky limit. Compare these limits before introducing self-heating in arrays.

[Murphy and Good (1956)](https://doi.org/10.1103/PhysRev.102.1464) · [Cold reference case](../../../experiments/planar-emission.md)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Why Murphy–Good changes both factors](murphy-good.md) · [Next · From electrode voltage to extracting field](../electrostatics/laplace-equation.md)
