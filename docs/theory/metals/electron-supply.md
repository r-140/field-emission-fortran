# 7. Counting incident states

An occupied state contributes its normal speed times its transmission probability. For the positive magnitude of emitted charge flux,

$$
J=\frac{2e}{h^3}\int_{p_x>0}\frac{p_x}{m} n(E,T)\mathcal D(E_x)\,d^3p.
$$

Use $v_xdp_x=dE_x$ and integrate azimuth in the transverse momentum plane, giving $dp_y dp_z=2\pi m\,dE_\parallel$ after angular integration. At zero temperature $0\le E_\parallel\le E_F-E_x$. Thus with $K=4\pi me/h^3$ and energies in joules,

$$
J=K\int_0^{E_F}(E_F-E_x)\mathcal D(E_x)\,dE_x
=K\int_0^{E_F}\varepsilon\mathcal D(\phi+\varepsilon)\,d\varepsilon .
$$

In the last expression transmission is parameterized by barrier height. At the Fermi edge the allowed transverse disk shrinks to zero. Further below the edge the disk grows, but transmission falls rapidly.

![Supply, transmission and their product on a common energy axis](../figures/book-supply.svg)

If $\mathcal D/\mathcal D_F\simeq e^{-\varepsilon/d_F}$, differentiating $\varepsilon e^{-\varepsilon/d_F}$ locates the peak at $d_F$. The mean deficit is $2d_F$ when the upper limit can be extended to infinity. These are normal-energy deficits, distinct from total energy measured below the Fermi level.

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · The metal–vacuum energy reference](work-function.md) · [Next · The elementary Fowler–Nordheim equation](fowler-nordheim.md)
