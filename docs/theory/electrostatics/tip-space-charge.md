# 12d. Vacuum space charge around a metallic tip

[EV-06](../../../experiments/ev06/README.md) implements a planar cold-beam
control and an axisymmetric fixed-path approximation for a sphere-on-cone
emitter. It preserves the empty-gap boundary-element method (BEM) and the
three emission laws from EV-05.

## Exact planar transport control

For a steady, unidirectional nonrelativistic beam emitted with zero
classical injection velocity, current continuity and energy conservation
give $v=\sqrt{2eV/m_e}$ and $\rho=-J/v$. For planar electrodes at 0 and
$V_a$, Poisson's equation is therefore

$$
V''=\frac{J}{\epsilon_0\sqrt{2eV/m_e}},\qquad
(V')^2=F_c^2+\frac{4J}{\epsilon_0\sqrt{2e/m_e}}\sqrt V.
$$

The second equation follows by multiplying the first by $2V'$. Set
$\theta=F_c/(V_a/d)$, and $j=J/J_{CL}$, with

$$
J_{CL}=\frac49\epsilon_0\sqrt{\frac{2e}{m_e}}\frac{V_a^{3/2}}{d^2}.
$$

With $u=V/V_a$, integrating the positive field from cathode to anode gives

$$
1=\int_0^1\frac{du}{\sqrt{\theta^2+(16/9)j\sqrt u}}.
$$

On the monotonically accelerating branch this yields the stable expression

$$
j(\theta)=\frac{3(1-\theta)(1+\sqrt{1+3\theta})^2}
{4(2+\sqrt{1+3\theta})}.
$$

It gives $j(0)=1$ (Child–Langmuir, $V/V_a=(x/d)^{4/3}$) and
$j(1)=0$ (Laplace, $V/V_a=x/d$). Solve
$J_{\rm em}(\theta V_a/d)=J_{CL}j(\theta)$ by bisection. The transport
relation is exact within these classical assumptions; the emission law
in this control still uses its locally planar barrier approximation.
The full charged potential is not substituted into the planar tunnelling
barrier. See [Forbes, 2008](https://doi.org/10.1063/1.2996005) and
[the Poisson chapter](poisson.md).

## Tip: boundary response to charge in transit

A planar diode formula with the apex field substituted for $V_a/d$ is not
a valid curved-tip transport reference. Instead, use the same conductor
and grounded-cathode reference as the empty-gap BEM. Write the potential
as

$$
V(\mathbf x)=V_{\rm vac}\,p(\mathbf x)
+\sum_k q_k\,[M(\mathbf x)s_k-K_k(\mathbf x)].
$$

Here $p$ is the unit-voltage Laplace solution; $q_k\ge0$ is an expected
electron count; $K_k$ is the positive potential magnitude of a regularized
unit electron ring plus its opposite-sign anode-plane image; $M$ maps
the cathode panel coefficients to potential. At cathode collocation
points solve $M_cs_k=K_k$ to enforce zero perturbation of the metal
potential. The plane image enforces zero perturbation at the plane.
Differentiate this response along the outward normal for local field, or
evaluate it at all normal-barrier quadrature points for curved WKB.
The microscopic single-electron image interaction remains in the barrier;
it is not deposited again as beam charge.

Each group of surface rings emits current magnitude $\Delta I_g$.
An electron in a classical empty-gap path follows

$$
m_e\ddot{\mathbf x}=e\nabla V_L.
$$

Use a normalized trajectory at unit voltage, quadrature over its flight
time and axial averaging of the electron positions. Direction and
geometrical path remain fixed during the iteration. At current voltage
and charged potential, rescale each time weight by the square root of
the ratio of empty-gap unit potential to actual potential, using
$v=\sqrt{2eV/m_e}$. Each quadrature node then contributes
$q_k=\Delta I_g\Delta t_k/e$. This preserves charge residence time along
the represented paths but does not solve the transverse equation of motion
in the charged field.

Update local emission, circuit voltage
$V_{\rm vac}=V_{\rm app}-\Delta V_c-R_s I$, and the charge estimate
by relaxation. Require both the charge and the total-current relative
residuals to be below $2\times10^{-4}$. Negative potential along a
represented flight path, missing significant emitted flux, trajectory
failure, domain failure and lack of convergence are not accepted as
resolved calculations.

## Applicability and independent diagnostic

EV-06 flags a frozen-path solution outside a weak-response screening gate
(apex field reduction above 10% or relative potential reduction on the
path above 15%). These heuristic conditions are not a proved error bound.
The regularization, missing segment before classical launch, omitted
flank charge, group averaging, and inability to bend or reflect trajectories
all limit the solution. A fully self-consistent Poisson–trajectory or PIC
calculation with independently converged deposition and microscopic launch
conditions is a separate task.

For a prescribed observed current, normalize the empty-gap cap current
distribution to that current and compute just the first Poisson response.
With representative flight time $\tau$, the mean number of electrons
in transit is $\langle N\rangle=I\tau/e$. If this is much less than one,
the continuous density is an ensemble average, not a simultaneous
physical cloud. It does not describe individual electron correlations,
quantum transport, charging events or current noise. The first-response
calculation is a diagnostic conditional on the adopted geometry, voltage
and injection model, not an upper bound on all possible screening.

## Self-consistent trajectories (EV-06D)

The [EV-06D extension](../../../experiments/ev06d/README.md) removes the
frozen-path direction approximation while retaining the same stationary
regularized beam source. At each outer iteration solve for a new induced
surface charge using the actual ring positions, evaluate the combined
potential and its spatial gradient, then re-integrate the Newton equation
in that field. In the discrete ring potential the radial and axial
derivatives of the elliptic-integral kernel are evaluated analytically.
Recompute the launch velocity from the charged potential and the
Gauss–Legendre charge weights from actual anode flight times.

Relax the current, deposited electron counts, ring locations and flight
times until the source, paths and emission reproduce themselves. Monitor
both motion of the charge nodes and charge magnitude: two beams with
the same total charge need not produce the same extracting field.
Energy conservation, anode arrival, cathode boundary residual and
charge/residence-time identity are separate checks. This is a
self-consistent stationary mean-field solution for the represented cap
beam, not a time-resolved PIC or quantum-transport calculation.
The limitations associated with the classical launch, regularization,
unrepresented flank beam and microscopic barrier remain.

[Contents](../../theory.md) · [Previous · Voltage losses](voltage-loss.md)
