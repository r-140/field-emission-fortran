# 8. The elementary Fowler–Nordheim equation

Why does a single exponential transmission law produce a current proportional to $F^2$ times that exponential? Start in SI units with $B=4\sqrt{2m}/(3e\hbar)$ and $G(H)=BH^{3/2}/F$. Expand about the largest occupied normal energy at zero temperature.

$$
G(\phi+\varepsilon)\simeq G(\phi)+\varepsilon/d_F,\qquad
d_F=1/G'(\phi)=\frac{2F}{3B\sqrt\phi}.
$$

If $d_F\ll E_F$ and the slope varies little across the contributing interval, extend the upper limit to infinity. With $z=\varepsilon/d_F$,

$$
J\simeq K e^{-G(\phi)}d_F^2\int_0^\infty ze^{-z}\,dz
=\frac{e^3F^2}{16\pi^2\hbar\phi}\exp(-B\phi^{3/2}/F).
$$

The dimensionless integral equals one by integration by parts. The supply integral contributes two powers of the energy width. The triangular action contributes the $3/2$ power of the work function.

## From equation to code

Substitute $\phi_{\rm J}=e\phi_{\rm eV}$ numerically. With $a=e^2/(16\pi^2\hbar)$ and $b=Be^{3/2}$ in the [practical convention](../appendices/notation.md),

$$
J_{\rm FN}=\frac{aF^2}{\phi}\exp(-b\phi^{3/2}/F).
$$

For 4.55 eV and 4 GV/m this gives $d_F=0.1830$ eV and $J=3.435\times10^5$ A/m². At fixed work function the slope of $\ln(J/F^2)$ against $1/F$ is $-b\phi^{3/2}$ using fixed numerical units. This is a useful implementation check for an ideal triangular barrier. It cannot establish the shape of an experimental barrier.

[Logarithmic implementation](../../../src/emission.f90) · [Planar test](../../../test/test_planar_emitter.f90) · [Planar report](../../../experiments/planar-emission.md) · [Tungsten comparison](../../../experiments/tungsten-madanat/README.md)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Counting incident states](electron-supply.md) · [Next · How a conductor reshapes the barrier](schottky-nordheim.md)
