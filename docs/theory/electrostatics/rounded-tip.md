# 13. Field enhancement and shape

A conducting cap joined tangentially to a cone is equipotential. The normal derivative can vary strongly along it. Define $\beta=F_{\rm apex}/(V_a/D)$ with $D$ measured from the cathode base plane. The [rounded-tip experiment](../../../experiments/rounded-tip.md) uses $D=600$ nm, height $h=400$ nm and radius $R=100$ nm. Thus $h/R=4$ and the remaining gap is 200 nm. Using that gap for the reference field would divide the reported enhancement by three.

## What to hold fixed

For a fixed domain and geometry, multiplying all potential differences by two doubles the Laplace field while leaving $\beta$ unchanged. Changing height at fixed $D$ changes both aspect ratio and gap. A useful control repeats the sweep at fixed gap and records both reference distances.

## When the local plane fails

Along the normal, $V(s)-V(0)=Fs+V''(0)s^2/2+\cdots$ on an extracting patch. Compare barrier width $L$ with both principal radii and check $|V''(0)|L/(2F)\ll1$. A 1 nm barrier at a 100 nm pole gives $L/R=0.01$. This scale check alone does not bound the exponential current error. Curvature also changes the image interaction.

[Geometry](../../../src/geometry.f90) · [Grid](../../../src/tip_grid.f90) · [Normal field](../../../src/normal_field.f90) · [Cap experiment](../../../experiments/cap-laplace/README.md)

---

[Contents](../../theory.md) · [Symbols](../appendices/notation.md) · [Previous · From electrode voltage to extracting field](laplace-equation.md) · [Next · Where the current originates](surface-integration.md)
