# 17. Convergence and numerical range

Suppose $Q(h)=Q_0+Ch^p$ to leading order. For successive refinement by $r$ use

$$
p\simeq\frac{\ln|(Q_1-Q_2)/(Q_2-Q_3)|}{\ln r},\qquad
Q_0\simeq Q_3+\frac{Q_3-Q_2}{r^p-1}.
$$

The 32, 48 and 72 cell series has $r=1.5$. Check the signs and stability of differences before extrapolating. The [surface totals](../../../experiments/surface-profile/README.md) change by about 0.91% from 48 to 72. That difference is not an uncertainty bound. Vary solver tolerance, outer boundary, mesh and integration intervals independently.

## Why the current converges differently

Differentiating elementary FN gives $d\ln J/d\ln F=2+G$. At $G=16.57$ a 0.1% field error produces roughly 1.86% current error to first order. Verify the derivative at the surface as well as the potential.

For positive fields and fixed numerical units compute $\ln J=\ln a+2\ln F-\ln\phi-G$. Retain the logarithm for very weak currents. Exponentiating it can still underflow. Handle zero extraction before taking a logarithm. Verify code against analytic limits, then assess model assumptions against independent measurements.

[Logarithmic FN](../../../src/emission.f90) · [Convergence study](../../../experiments/cap-convergence/README.md) · [Sphere tests](../../../test/test_spheres.f90)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Solving the axisymmetric field](finite-differences.md) · [Next · From an isolated tip to a gated array](../arrays/spindt.md)
