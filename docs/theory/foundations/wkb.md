# 3. From local decay to the WKB action

How can a varying barrier be reduced to one transmission estimate? Insert $w=\exp(iS/\hbar)$ into the stationary equation.

$$
(S')^2-i\hbar S''=2m(E-U).
$$

To leading order $S'=\pm p$ with $p=\sqrt{2m(E-U)}$. The next order gives an amplitude proportional to $1/\sqrt{|p|}$. In the allowed region the phase accumulates as $\pm\int p\,dx/\hbar$. In the forbidden region $p=i\hbar\kappa$, giving two local solutions $\kappa^{-1/2}\exp(\pm\int\kappa\,dx)$.

## Transmission

Squaring the attenuation across the forbidden interval supplies the factor of two in

$$
G(E)=\frac{2\sqrt{2m}}{\hbar}\int_{x_1}^{x_2}\sqrt{U(x)-E}\,dx,\qquad
\mathcal D\simeq e^{-G}.
$$

For constant excess height this returns $2\kappa L$. Chapter 2 shows exactly which interface factor this leading exponential misses. For a smooth barrier require $|\kappa'|\ll\kappa^2$ away from turning points and a large action for deep tunneling. Near a simple turning point the amplitude formula diverges. Linearize the potential there and match to Airy functions.

**Numerical check.** Integrate the square root of the excess energy. Integrating the area under the potential itself has the wrong dimensions. Compare with the [triangular-barrier test](../../../test/test_triangular_barrier.f90).

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Transmission through a rectangular barrier](quantum-tunneling.md) · [Next · A linear field and the triangular barrier](triangular-barrier.md)
