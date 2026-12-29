# 12c. Contact potential and series resistance in field-emission measurements

The voltage at the terminals of the measuring circuit need not equal
the voltage that sets the electrostatic field in the vacuum. These two
corrections have distinct origins and must not be fitted interchangeably
with the emission barrier.

## Contact potential: sign convention

Let $V_{\mathrm{app}}>0$ be the externally measured voltage of the anode
relative to the cathode, and let the electron charge be $-e$ with $e>0$.
At zero current and zero external voltage the electrochemical Fermi levels
of the connected metals coincide. Their vacuum levels immediately outside
each metal differ by the work-function difference. At a positive applied
bias the anode Fermi level is lower by $eV_{\mathrm{app}}$. Consequently

$$
E_{\mathrm{vac},a}-E_{\mathrm{vac},c}
= \phi_a-\phi_c-eV_{\mathrm{app}}.
$$

The extracting vacuum potential difference is then
$V_{\mathrm{vac}}=V_{\mathrm{app}}-\Delta V_c$ with
$\Delta V_c=(\phi_a-\phi_c)/e$ when work functions are in joules.
When quoted in eV, their numerical difference is in volts. For W facing Au,
Li et al. use 4.5 and 5.1 eV respectively, giving a representative
$\Delta V_c=+0.6$ V. This is a material-model estimate, not a measured
contact potential of this individual specimen. It assumes spatially uniform
surfaces and that the terminal bias has not already been corrected for contact
potential. It is not a change of the W work function in the emission equation.

## Ohmic voltage loss

With a positive total emitted current $I$ in amperes and a lumped passive
series resistance $R_s$ in ohms (tip, contacts, wiring or external circuitry),

$$
V_{\mathrm{app}}=V_{\mathrm{vac}}+\Delta V_c+R_s I.
$$

A one-dimensional estimate for a homogeneous conical shank with length L
and radius $r(z)=r_n+(r_b-r_n)z/L$ is

$$
R_{\mathrm{shank}}=\int_0^L\frac{\rho\,dz}{\pi r(z)^2}
=\frac{\rho L}{\pi r_n r_b}.
$$

Here $\rho$ is resistivity in Ω m and all lengths are in m. The formula
also has the cylindrical limit $\rho L/(\pi r_n^2)$. It excludes cap
spreading resistance, nanoscale transport, the remainder of the wire,
contacts and the source-measurement circuit. Integrating a fictitious
axial current over the spherical cap to the zero-radius pole would diverge:
the emitted current actually leaves over the surface and its internal
distribution must instead be determined by current conservation.

## Coupling the circuit and emission

For fixed geometry a Laplace solution gives a unit-voltage normal field
$\gamma(s)$ and unit-voltage vacuum-drop profile $p(s,x)$.
At the actual vacuum voltage, scale both by $V_{\mathrm{vac}}$;
the image-charge interaction and local emitter work function stay fixed.
Using any chosen local current law, integrate its current density over
the emitting surface:

$$
I_0(V)=\int_S J\big(F(s;V),H(s,x;V)\big)\,dA.
$$

The circuit equation is a scalar nonlinear root problem

$$
g(V)=V+\Delta V_c+R_s I_0(V)-V_{\mathrm{app}}=0.
$$

If the supported emission curve is increasing and $R_s\geq0$, $g$ is strictly
increasing, so any bracketed root is unique. This is negative feedback:
a larger emission current reduces the vacuum voltage. Do not subtract
$R_s I_0(V_{\mathrm{app}})$ and then evaluate the law once, because
$I$ itself changes. The model assumes a conducting equipotential cathode
surface after the lumped drop; it is not a distributed conductivity or
space-charge solver.

For a prescribed positive target current $I_*$, invert the *uncorrected*
law to find $V_0(I_*)$. Then the terminal bias predicted by the circuit is

$$
V_{\mathrm{app,pred}}(I_*)=V_0(I_*)+\Delta V_c+R_s I_*.
$$

This also makes voltage-loss hypotheses directly falsifiable. If measured
crossing voltages are $V_m(I_*)$, the required additional loss is

$$
\Delta V_{\mathrm{req}}=V_m(I_*)-V_0(I_*),\qquad
R_{\mathrm{req}}=\frac{\Delta V_{\mathrm{req}}-\Delta V_c}{I_*}.
$$

These are diagnostic equivalents conditional on the selected emission
law and geometry, not independent measurements. A true constant resistor
would give the same nonnegative R across current and gap. A material contact
potential would not grow with current or electrode separation under the
uniform-surface assumptions. A free fitted offset is not automatically
a contact potential.

For numerical evaluation use a monotone interpolation of $\ln I_0$ versus
$1/V$ on a directly computed, validated voltage interval. Reject a root
outside that interval rather than extrapolating or interpreting the invalid
state as zero current. Distinguish interpolation, discretization and
physical-model error. A voltage-dependent change of the barrier may resemble
a series loss over a restricted range. Fitting only on a declared subset,
then withholding entire gaps and current levels, is essential to discriminate
the hypotheses.

- [Li et al. (2025), tungsten nanogap benchmark](https://doi.org/10.1038/s41467-025-60607-6) — work functions in the Fig. 3 discussion; the authors' empirical MG voltage multiplier is not a measured series resistance.
- [Cezairliyan and McClure (1971), NBS resistivity of tungsten, Table 5](https://doi.org/10.6028/jres.075A.027) — room-temperature bulk comparison used for the shank scale.
- [EV-05 experiment](../../../experiments/ev05/README.md)
