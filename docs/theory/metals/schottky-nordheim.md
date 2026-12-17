# 9. How a conductor reshapes the barrier

An electron at $x>0$ polarizes a conducting half-space. The induced field in vacuum equals that of an image charge $+e$ at $-x$. The separation is $2x$, so the force is $-C/x^2$ with $C=e^2/(16\pi\epsilon_0)$. Integrating the force from infinity gives $-C/x$. Using the pair energy of two independent charges would double this answer because the image follows the electron.

## Two turning points

In SI units the excess above incident normal energy is $M(x)=H-eFx-C/x$. Its derivative vanishes at $x_m=\sqrt{C/(eF)}$. The maximum is $H-\Delta$ with $\Delta=2\sqrt{eFC}$. Multiply $M=0$ by $x$ and solve the quadratic.

$$
f_H=\Delta^2/H^2,\qquad x_{1,2}=\frac{H}{2eF}(1\mp\sqrt{1-f_H}).
$$

![Triangular and image-rounded barriers at the Fermi level](../figures/book-barrier.svg)

For $H=4.55$ eV and 4 V/nm, $x_m=0.300$ nm, $x_1=0.0856$ nm and $x_2=1.0519$ nm. The maximum drops by 2.40 eV. Replacing the work function by 2.15 eV in a triangle would predict a width of only 0.538 nm, far below the actual 0.966 nm.

At $f_H=1$ the turning points merge. This is a model threshold for one normal energy. It says nothing about when an emitter fails. The classical image potential is singular at zero and lacks atomic surface structure.

[Detailed electrostatic derivation](../murphy-good.md) · [Surface-field example](../../../experiments/cap-laplace/README.md)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · The elementary Fowler–Nordheim equation](fowler-nordheim.md) · [Next · Why Murphy–Good changes both factors](murphy-good.md)
