# 1. Stationary states and flux

Can a time-independent probability density describe electrons leaving a metal? Consider a static potential energy $U(x)$ and the time-dependent Schrödinger equation $i\hbar\partial_t\Psi=\hat H\Psi$. Substitution of $\Psi=w(x)q(t)$ gives

$$
i\hbar\frac{\dot q}{q}=\frac{\hat H w}{w}=E,\qquad
\hat H w=-\frac{\hbar^2}{2m}w''+Uw=Ew.
$$

The two sides depend on independent variables, so their common value is constant. The eigenvalue $E$ is the energy of the stationary state. Its time factor $q=e^{-iEt/\hbar}$ has unit modulus. Thus $|\Psi|^2=|w|^2$ even when the phase varies in space.

## Which solutions survive?

For constant $U$, the equation $w''=2m(U-E)w/\hbar^2$ determines the local shape.

| Region | Solutions | Scale |
|---|---|---|
| $E>U$ | $e^{\pm ikx}$ | $k=\sqrt{2m(E-U)}/\hbar$ |
| $E<U$ | $e^{\pm\kappa x}$ | $\kappa=\sqrt{2m(U-E)}/\hbar$ |
| $E=U$ throughout an interval | $A+Bx$ | Zero curvature |

An isolated crossing with nonzero slope requires the linear-potential solution in chapter 4. At a finite step with constant mass, both $w$ and $w'$ are continuous. In an infinite well, $w(0)=w(L)=0$ leaves only $\sin(n\pi x/L)$ with $E_n=\hbar^2\pi^2n^2/(2mL^2)$ for positive integers $n$.

## Open boundaries

For emission we specify an incoming wave in the metal and no incoming wave in vacuum. These conditions select scattering amplitudes for each incident energy. Use flux normalization for these extended states. Subtracting the conjugate Schrödinger equation multiplied by $\Psi$ from the original multiplied by $\Psi^*$ gives probability conservation,

$$
\partial_t|\Psi|^2+\partial_x j_p=0,\qquad j_p=\frac{\hbar}{m}\operatorname{Im}(w^*w').
$$

For $w=Ae^{ikx}$, $j_p=\hbar k|A|^2/m$. Stationarity makes this flux constant in space. It can be nonzero.

[Further reading · OpenStax §7.3](https://openstax.org/books/university-physics-volume-3/pages/7-3-the-schrodinger-equation)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Next · Transmission through a rectangular barrier](quantum-tunneling.md)
