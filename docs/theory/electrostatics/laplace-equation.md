# 12. From electrode voltage to extracting field

The emission law needs a local field. For a uniform vacuum permittivity, Gauss’s law and $\mathbf E=-\nabla V$ give $\nabla^2 V=-\rho/\epsilon_0$. Neglecting emitted space charge gives Laplace’s equation. Conductors fix the voltage on their surfaces. For an outward metal normal $\mathbf n$, use $F=\max(0,\nabla V\cdot\mathbf n)$ since the electron charge is negative.

## Parallel plates as a sign check

With $V(0)=0$ and $V(d)=V_a$, integration of $V''=0$ gives $V=V_a x/d$. A positive 100 V bias across 600 nm gives $F=1.667\times10^8$ V/m. Reversing the bias suppresses extraction at this cathode. Taking the absolute field without checking its sign would miss that change.

[Plate model](../../../src/parallel_plates.f90) · [Experiment](../../../experiments/parallel-plates.md) · [Distance tests](../../../test/test_parallel_plates.f90)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · One energy integral across emission regimes](../metals/thermal-field-emission.md) · [Next · Field enhancement and shape](rounded-tip.md)
