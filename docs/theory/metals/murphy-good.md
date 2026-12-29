# 10. Why Murphy–Good changes both factors

Use the same supply integral and change the action. With $u=eFx/H$ the ratio of rounded to triangular actions becomes

$$
v(f_H)=\frac32\int_{u_1}^{u_2}\sqrt{1-u-\frac{f_H}{4u}}\,du,\qquad
u_{1,2}=\frac{1\mp\sqrt{1-f_H}}2.
$$

At zero scaled field the integral gives one after multiplication by $3/2$. As the roots merge it tends to zero. At fixed field $f_H\propto H^{-2}$, so $df_H/dH=-2f_H/H$. In practical units,

$$
\frac{d}{dH}\left[\frac{bH^{3/2}}F v(f_H)\right]
=\frac{3b\sqrt H}{2F}\underbrace{\left[v(f_H)-\frac43 f_H v'(f_H)\right]}_{t(f_H)}.
$$

## The slope sets the supply width

At $H=\phi$ write $f=f_\phi$. The inverse slope is $d_F^{\rm tri}/t(f)$. Since the supply integral contains its square,

$$
J_{\rm MG}(0)=\frac{aF^2}{\phi t(f)^2}\exp[-v(f)b\phi^{3/2}/F].
$$

For a quick estimate use $v\simeq1-f+(f/6)\ln f$ and its consistent derivative giving $t\simeq1+f/9-(f/18)\ln f$. The figures below use these approximations at 4.55 eV and 4 GV/m.

| Quantity | Triangle | Image-rounded |
|---|---:|---:|
| Action | 16.5743 | 10.980 |
| Width in energy (eV) | 0.1830 | 0.1742 |
| Current density (A/m²) | 3.435e5 | 8.368e7 |

Here $f=0.2782$. The exponential increases the current by about 269 while the supply factor multiplies it by 0.906. The net ratio is about 244. These are approximate model predictions. The [current Fortran routine](../../../src/emission.f90) evaluates elementary FN. Keep the same field and work function when comparing future MG calculations.

[Curvature of the tunnelling barrier](curved-barrier.md) · [Full derivation, numerical quadrature and tungsten pole](../murphy-good.md) · [Forbes et al. on approximations](https://pmc.ncbi.nlm.nih.gov/articles/PMC8074945/)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · How a conductor reshapes the barrier](schottky-nordheim.md) · [Next · One energy integral across emission regimes](thermal-field-emission.md)
