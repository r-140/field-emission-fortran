# 15. Quadrature for currents and actions

For equal steps $h$ the midpoint sum $h\sum_i g(x_i+h/2)$ integrates a linear function exactly on each interval. For smooth data the first omitted even Taylor term produces a global error of order $h^2$. The trapezoid rule averages endpoints. Simpson’s rule combines adjacent intervals to cancel the leading smooth error.

## Square-root endpoints

The triangular integrand has an unbounded derivative at the exit. Substitute $x=x_t(1-z^2)$ and reverse the limits. The integral becomes $2x_t\sqrt H\int_0^1 z^2\,dz$. Two-point Gauss–Legendre quadrature on this interval integrates that polynomial exactly in exact arithmetic.

For the rounded barrier use $u=u_1+(u_2-u_1)\sin^2\theta$ to soften both endpoints. Evaluate $u_1=f/[2(1+\sqrt{1-f})]$ to avoid cancellation at small $f$. Compare the [detailed quadrature](../murphy-good.md) with the [triangular reference](../../../test/test_triangular_barrier.f90). Refine surface quadrature separately from the field mesh to isolate its error.

[Cap sweep](../../../experiments/cap-sweep.md) · [Cap tests](../../../test/test_cap_current.f90)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Where the current originates](../electrostatics/surface-integration.md) · [Next · Solving the axisymmetric field](finite-differences.md)
