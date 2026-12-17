# 16. Solving the axisymmetric field

Away from the axis the operator is $V_{rr}+V_r/r+V_{zz}$. On an equal grid of spacing $h$ at $r=ih$, centered differences give the interior target

$$
V^*_{i,j}=\tfrac14[(1+1/(2i))V_{i+1,j}+(1-1/(2i))V_{i-1,j}+V_{i,j+1}+V_{i,j-1}].
$$

At the axis symmetry gives $V_r=0$ and the radial operator tends to $2V_{rr}$. The corresponding target is $(4V_{1,j}+V_{0,j+1}+V_{0,j-1})/6$. A constant voltage must be preserved by both formulas.

## Iteration and boundaries

Jacobi reads the preceding sweep. Gauss–Seidel uses updated neighbors immediately. SOR sets $V\leftarrow V+\omega(V^*-V)$ using the latest neighbors. At $\omega=1$ it reduces to Gauss–Seidel. Compare the converged field as well as iteration counts.

A staircase snaps the metal to mesh nodes. An intersection treatment uses the actual distance to the conductor along a cut grid edge, requiring unequal-distance weights. For distances $a,b$ to the left and right, the second derivative estimate is $2[(V_R-V)/b-(V-V_L)/a]/(a+b)$. The simple interior stencil cannot be reused unchanged there.

[Solver](../../../src/laplace.f90) · [Relaxation tests](../../../test/test_relaxation.f90) · [Boundary comparison](../../../experiments/rounded-tip.md)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Quadrature for currents and actions](quadrature.md) · [Next · Convergence and numerical range](convergence.md)
