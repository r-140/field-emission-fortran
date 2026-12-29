# 12b. Coupling electrostatics to cold emission

This chapter describes the [planned experiments](../../../ROADMAP.md#vacuum-space-charge-and-automatic-solver-selection). The existing Laplace solution supplies the control. [EV-06](../../../experiments/ev06/README.md) implements the exact planar control and a [fixed-path tip response](tip-space-charge.md); the full trajectory loop described below remains a separate validation task.

## Which field enters the barrier?

For a grounded metal and outward normal $\mathbf n$, evaluate $F=\max(0,\nabla V\cdot\mathbf n)$ on the vacuum side. An electron moving a short distance $s$ outward loses potential energy $e[V(s)-V(0)]\simeq eFs$. With work function in joules, the triangular barrier is $\phi-eFs$. Use the local planar approximation only when the field varies little across the tunneling distance and the curvature radius is large compared with that distance.

Select [elementary FN](../metals/fowler-nordheim.md) or [cold MG](../metals/murphy-good.md) with the units of that law. MG includes the microscopic image interaction. The macroscopic Poisson source represents electrons in transit. Adding the image interaction again to that source would double count it.

## Close the feedback loop

1. Solve the empty gap at fixed electrode voltages. Evaluate the local emission law and [integrate over the surface](surface-integration.md) to obtain the Laplace prediction.
2. Transport the emitted flux. For plates use [the planar density](poisson.md). For a tip integrate $m_e\ddot{\mathbf r}=e\nabla V$. A surface ring emitting current magnitude $\Delta I$ contributes charge $-\Delta I\,\Delta t$ in a cell traversed in time $\Delta t$. Sum contributions and divide by the cell volume. Resolve the launch region and account for gate interception.
3. Solve Poisson with the same electrode potentials. In axial symmetry the vacuum operator is $r^{-1}\partial_r(r\partial_r V)+\partial_z^2 V$, with $\partial_r V=0$ on axis. Mix old and new potentials, then recompute the emission.
4. Require small Poisson residual, stable field and current, and balanced particle fluxes. Repeat on finer meshes. Reject unconverged points. Reflected beams require a transport model that handles multiple velocities at one position.

For a planar metal, bypass the mesh for an independent check. Bisect on $[0,1]$ to solve

$$
J_{\rm em}(\theta F_L,\phi)=J_{CL}j(\theta),\qquad F_L=V_a/d.
$$

The left side rises with field while the [transport branch](poisson.md#two-independent-benchmarks) falls. At fixed $F_L$, $J_{CL}$ scales as $d^{-1/2}$. Doubling the gap leaves Laplace emission unchanged but reduces the transport limit by a factor of $\sqrt 2$.

## Choosing the vacuum equation

Compare predictions at the same bias and with the same emission law. For positive currents define

$$
\delta_I=|I_L-I_P|/I_P,\qquad
\delta_F=|F_L-F_P|/F_L .
$$

Use current density for plates and integrated emitted current for tips. Specify a separate tolerance for collected current if that is the observable. Near zero use an absolute current tolerance and flag unresolved ratios. For log currents compute the relative error as the absolute value of expm1 applied to their log difference.

For weak planar charge, expanding $j(\theta)$ gives $1-\theta\simeq(16/27)J/J_{CL}$. With $S_F=\partial\ln J_{\rm em}/\partial\ln F$, a first estimate of the relative current error is

$$
\widehat\delta_J\simeq \frac{16}{27}S_F\,J_{\rm em}(F_L,\phi)/J_{CL}.
$$

This estimate explains the amplification of small field errors. It is not a guaranteed bound. Use the scalar root for planar decisions. For tips and arrays calibrate an error estimate against full solutions, including grid uncertainty. Never substitute apex field into a planar gap formula to certify a tip.

In automatic mode accept Laplace only within a validated domain when estimated error plus a validated safety margin fits the requested tolerance. Otherwise solve Poisson. Report the chosen model, tolerance, estimate, validation domain and reason. If Poisson fails, return an unresolved status. Retain forced modes to reproduce every comparison.

## Semiconductor cathodes

Fix the back contact and anode voltages. Allow the surface potential to respond. Inside the solid solve

$$
\nabla\cdot(\epsilon_s\nabla V_s)=-[e(p-n+N_D^+-N_A^-)+\rho_{\rm trap}].
$$

Here $n,p$ are carrier densities, $N_D^+,N_A^-$ are ionized dopant densities and $\rho_{\rm trap}$ is bulk trapped charge. Couple this equation to [electron and hole continuity and drift–diffusion](https://www.iue.tuwien.ac.at/phd/entner/node9.html). In a homogeneous solid the conduction band shifts by $-e\Delta V_s$. Surface occupancy and the vacuum barrier both change with bias.

For a normal pointing into vacuum and no explicit dipole sheet, impose

$$
V_v=V_s,\qquad \mathbf n\cdot(\mathbf D_v-\mathbf D_s)=\sigma_s .
$$

Count surface states once in the sheet charge $\sigma_s$. Match the outward electron particle flux to $J_{\rm em}/e$ in steady state without other surface reactions. Compute emission from occupied semiconductor states and transmission through the surface barrier. A metal MG supply cannot by itself predict carrier starvation.

| Case | Solid | Vacuum | Question |
|---|---|---|---|
| A | Fixed reference surface potential and supply | Laplace | What does the frozen surface predict? |
| B | Poisson and carrier transport | Laplace | How much does the solid respond? |
| C | Same frozen surface as A | Poisson and beam transport | How much does the beam screen a fixed source? |
| D | Poisson and carrier transport | Poisson and beam transport | How do both responses interact? |

Use the same transmission model in all cases. Frozen controls still respond to vacuum field through transmission. At each bias record $I_D-I_B-I_C+I_A$ to measure nonadditivity on the current scale. Compare B with D to validate automatic vacuum selection. The solid may require Poisson even when vacuum charge is negligible.

[Contents](../../theory.md) · [Previous · Poisson](poisson.md) · [Next · Field enhancement and shape](rounded-tip.md)
