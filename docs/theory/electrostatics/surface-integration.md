# 14. Where the current originates

With conventional charge current density $\mathbf J$ and outward metal normal, the emitted magnitude is $J=-\mathbf J\cdot\mathbf n$ for outward electron flow. Rotating a meridian element $ds$ at radius $r$ sweeps area $2\pi r\,ds$. Hence

$$
I(s)=2\pi\int_0^s r(u)J(u)\,du,\qquad A_{\rm eff}=I_{\rm total}/J_{\rm apex}.
$$

On a spherical cap $r=R\sin\theta$ and $ds=R\,d\theta$. A uniform density should return $2\pi R^2(1-\cos\theta_{\rm end})J$. This provides a geometry-only test before introducing an exponential field law.

Define $s_{99}$ by $I(s_{99})=0.99I_{\rm total}$. In the [surface report](../../../experiments/surface-profile/README.md) at 72 cells per radius it is 51.45 nm along the surface. The pole has maximal density but zero ring circumference. Recompute the cumulative profile when the barrier model or geometry changes.

[Cap integrator](../../../src/cap_current.f90) · [Full profile](../../../example/surface_profile.f90) · [Surface test](../../../test/test_surface.f90)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Field enhancement and shape](rounded-tip.md) · [Next · Quadrature for currents and actions](../numerical-methods/quadrature.md)
