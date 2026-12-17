# 4. A linear field and the triangular barrier

Let $x$ increase into vacuum and $F>0$ denote an extracting field magnitude. With excess energy $U-E=H-eFx$, the surface step is at zero and the smooth turning point is $x_t=H/(eF)$. Only the latter is a zero of the linear potential excess.

## Wave at the exit

Set $\ell=(\hbar^2/2meF)^{1/3}$ and $\xi=(x_t-x)/\ell$. Then $w_{\xi\xi}-\xi w=0$, so $w=C\operatorname{Ai}(\xi)+D\operatorname{Bi}(\xi)$. For positive large $\xi$ the two solutions scale as $\xi^{-1/4}\exp(\mp2\xi^{3/2}/3)$. For negative $\xi$ they oscillate. With our time convention $\operatorname{Bi}+i\operatorname{Ai}$ carries outgoing flux.

## Action in closed form

Substitute $u=H-eFx$ using joules and metres.

$$
G_{\rm tri}=\frac{2\sqrt{2m}}{e\hbar F}\int_0^H\sqrt u\,du
=\frac{4\sqrt{2m}}{3e\hbar F}H^{3/2}.
$$

At equal base width and height this action is two thirds of the rectangular result. With $H=4.55$ eV and $F=4$ V/nm, $x_t=1.1375$ nm and $G=16.5743$ using the [practical constants](../appendices/notation.md). The action is analytic. Transmission from its exponential still neglects detailed matching at the surface step.

[Fortran quadrature check](../../../test/test_triangular_barrier.f90) · [Planar experiment](../../../experiments/planar-emission.md)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · From local decay to the WKB action](wkb.md) · [Next · Which electrons reach the surface?](../metals/free-electron-gas.md)
