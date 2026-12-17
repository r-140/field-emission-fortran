# 2. Transmission through a rectangular barrier

Take $U=U_0$ on $0<x<L$ and zero outside, with $0<E<U_0$. Set $k=\sqrt{2mE}/\hbar$ and $\kappa=\sqrt{2m(U_0-E)}/\hbar$. Choose unit incident amplitude.

$$
w(x)=\begin{cases}
e^{ikx}+r e^{-ikx},&x<0,\\
C e^{-\kappa x}+D e^{\kappa x},&0<x<L,\\
s e^{ik(x-L)},&x>L.
\end{cases}
$$

Both exponentials are finite on the interval. Each alone carries zero flux. Their superposition carries $2\hbar\kappa\operatorname{Im}(C^*D)/m$. Dropping the growing term would prevent a transmitted current.

## Match the outgoing wave first

At $L$, continuity gives $Ce^{-\kappa L}=s(1-ik/\kappa)/2$ and $De^{\kappa L}=s(1+ik/\kappa)/2$. At zero use $w(0)+w'(0)/(ik)=2$ to eliminate $r$. Taking the squared modulus gives

$$
\mathcal D=\frac{j_{\rm out}}{j_{\rm in}}=|s|^2=
\left[1+\frac{U_0^2\sinh^2(\kappa L)}{4E(U_0-E)}\right]^{-1}.
$$

Equal asymptotic speeds allow the amplitude ratio here. For unequal speeds multiply it by $v_{\rm out}/v_{\rm in}$.

![Exact wave and density across a finite barrier](../figures/book-wave.svg)

For $E=U_0/2$ and $\kappa L=2$, transmission is $1/\cosh^2(2)\approx0.07065$. Check that reflection plus transmission equals one. At large $\kappa L$ the result approaches $16E(U_0-E)e^{-2\kappa L}/U_0^2$. The exponential captures the thickness dependence while interface matching fixes the coefficient.

[Further reading · OpenStax §7.6](https://openstax.org/books/university-physics-volume-3/pages/7-6-the-quantum-tunneling-of-particles-through-potential-barriers)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · Stationary states and flux](stationary-states.md) · [Next · From local decay to the WKB action](wkb.md)
