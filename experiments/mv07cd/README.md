# MV-07C/D · Stability and independent observables at matched current

## Problem statement

[MV-07A/B](../mv07/README.md) found 15 exact
Laplace + elementary FN (LF) and Poisson + cold planar MG (PM)
current coincidences in an ideal relativistic planar diode;
none in the examined classical domain. Agreement of total current
can conceal very different fields, charge distributions and voltage
responses. Quantify those differences and ask whether compensation
appears in the lower-voltage rounded-tip reference.

## Objective

At each of the 15 planar roots:
- Reconstruct potentials, fields, charge and flight times for LF,
  Laplace + MG (LM), Poisson + FN (PF) and PM at identical voltage,
  gap and work function.
- Compare differential conductance per emitting area, dJ/dV, not
  only J. Preserve both signed error decompositions from MV-07A.
- Perturb voltage or gap by ±1% and work function by ±0.05 eV
  independently. Re-solve the nearest shifted root where appropriate,
  holding the other physical inputs fixed; retain cases outside the
  examined domain or without a detected root.

For the axisymmetric pilot, compare all four total emitted
currents at identical vacuum voltage and geometry, including field,
area and anode spot proxies. Extend the existing MV-06B field
window without relabeling curved / energy-resolved models as planar MG.

## Theory

### Potential, charge and time

The [relativistic first integral](../../docs/theory/electrostatics/poisson.md)
from MV-07A gives the normalized position at potential U = V(x)/Va:

    x/d = integral_0^U [theta² + S h(u)]^(-1/2) du,
    theta = Fc/(Va/d), S = 2 J p(Va)/(eps0 e (Va/d)²),
    h(U) = p(Va U)/p(Va).

Invert this monotone spatial relation at each prescribed x/d.
The local electric field is (Va/d)sqrt(theta²+S h(U)).
The density in each Poisson branch is rho = −J/v(V), with
relativistic speed v; its zero-injection boundary value at the
cathode is singular and is deliberately not assigned a finite number.

Use the finite integrated negative-charge magnitude per cell:
eps0(F_right − F_left). Independently integrate residence time
over that cell and verify J dt = eps0 delta F. The empty-gap
Laplace solutions have zero included source; their hypothetical
ignored ballistic beam charge is separately reported as
J times p(Va)/(e F_L). It is not a self-consistent density.

### Differential conductance and compensation

At fixed geometry and work function, define the dimensionless
voltage elasticity eta = d log J/d log Va. Then
dJ/dVa = J eta/Va and the FN-plot slope
d log(J/Va²)/d(1/Va) = −Va(eta−2). Compute eta by centered
log-voltage differences with three independent step sizes and
Richardson extrapolation; repeat with doubled transport quadrature
order. For finite planar area A, dI/dVa = A dJ/dVa;
no arbitrary emitting area is introduced.

Compare G = log(LF/PM), the two paths
log(LF/LM)+log(LM/PM) and log(LF/PF)+log(PF/PM).
A candidate requires both separate approximations to fail while
their opposing signed terms leave a combined pass. Report numerical
sensitivity margins, not certified physical error bounds.

## Experimental design

**Planar:** re-evaluate the exact relativistic roots archived in
[MV-07A](../mv07/roots.csv). Work functions [eV] are inherited
uniform material inputs: W_Li 4.50, W 4.55, Mo 4.60, Pt 5.65.
No additional experimental material parameters are fitted.
Maintain the previous nominal scaled SN field ceiling 0.95
and Va ≤ 1 MV. Root shifts are obtained by a 41/81-point
bias search with extrema and refined crossings. Use a union of
linear normalized spatial nodes and logarithmically clustered
near-cathode nodes, and independently compare 64/128-point
quadrature profiles.

**Rounded tip:** re-use the 4 nm spherical cap, 1600 nm height,
uniform effective 4.50 eV work function and 5/80 nm gaps from
[MV-06B](../mv06/README.md), with earlier 24 individual runs
(12 paired cases) retained. Extend base nominal first-ring fields
to 10.5, 12 and 13 V/nm, below the common SN barrier-suppression
ceiling. Use the same vacuum voltage for both laws and solvers,
no contact or circuit loss. The mesh-32 base has six launch
groups, 12 temporal nodes, 0.16 nm launch and 0.12 nm softening.
At the strongest sampled base candidate, 80 nm/13 V/nm,
attempt a repeat on mesh 64, 12 groups, 16 temporal nodes,
0.08/0.06 nm launch/softening, smaller integration step and
fixed-point tolerance. This is a combined sensitivity study,
not independent convergence of each parameter.

At high emission, the Laplace starting current can overshoot
a stationary Poisson solution. Retry fractions of the *same law's*
empty-gap current as numerical seeds only. Each successful solve
must converge its own source current, positions, paths and field.
Failed attempts remain recorded, and no unresolved current is
silently set to zero. No tip radius perturbation around a matched
point is possible unless an actual matched point is found; this
pilot changes gap and bias only.

Reproduce:

```bash
.venv/bin/python -m unittest discover -s tests -v
MV07CD_BASE_ONLY=1 bash scripts/experiment.sh mv07cd
```

The optional `MV07CD_WORKERS=4` changes the number of tip
worker processes (default 2; native C ring evaluator requires
a C compiler). The highest-flux tip solves can take several minutes.
For the faster planar study alone use `bash scripts/experiment.sh mv07cd-planar`.
Set `MV07CD_BASE_ONLY=1` for the six new base tip pairs without the high-field mesh-64 check.
The optional separate `--refine-only` and `--report-only` commands in the tip driver
can continue a previously completed base checkpoint.

## Implementation

- [Planar profiles and stability](../../viz/mv07cd_planar.py):
  inverse first-integral spatial solution, independent adaptive
  cell residence-time quadrature, root shifts and derivative
  step/transport-order sensitivity.
- [Tip screen](../../viz/mv07_tip.py): subclass the unchanged
  [MV-06 paired solver](../../viz/mv06_tip.py) to retry numerical
  seeds at high current; enforce matching law-pair control and
  voltage metadata. Compute error decompositions, field, effective
  area and represented cap spot ratios from validated moving-path
  solutions. Store checkpoint after each complete pair.
- [Plotter](../../viz/mv07cd_report.py) and
  [unit tests](../../tests/test_mv07cd.py).
- All earlier laws, geometries and data remain unchanged.

## Assumptions and trade-offs

The planar results are ideal infinite-plate, uniform, relativistic
electrostatic solutions, not physically validated high-voltage
device operation. Finite area, transverse self-magnetic feedback,
heating, breakdown, reflection, temperature and material evolution
are not modeled. The cathode density singularity is a mathematical
zero-injection artifact; integrated cell charge is the robust quantity.

The finite tip is an axisymmetric classical regularized residence-time
mean-field model. First-ring field is not the exact pole field;
effective area is total current divided by first-ring current density;
spot RMS represents cap trajectories only. No fabricated cone paths
are added. At a 4 nm radius, planar MG is a comparison law, not
the validated curved or energy-resolved reference. The finite pilot
does not establish the absence of matches in other radii, geometries,
biases, work functions or omitted physics. Numerical sensitivity is
not an uncertainty bound for real emitters.

## Results

### MV-07C · Stability of the 15 ideal planar roots

90 parameter perturbations: 87 fixed-bias evaluations are within
the examined domain; three are outside it. Among 60 independent
gap/work-function changes, 59 have a shifted coincidence, one
(Mo, 20 µm, work function −0.05 eV) has no root in the
examined domain. The 30 bias changes leave geometry/material and
their mathematical root unchanged.

| Perturbation | Signed mismatch range at original bias |
|---|---:|
| Bias −1% | −5.25% to −4.16% |
| Bias +1% | +4.27% to +5.44% |
| Gap −1%, fixed bias | +3.81% to +4.88% |
| Gap +1%, fixed bias | −4.65% to −3.66% |
| Work function −0.05 eV | +5.72% to +9.09% |
| Work function +0.05 eV | −8.33% to −5.40% |

These ranges use only resolved perturbations. For example, at
W 30 µm the original 392.153 kV root moves to 388.655/395.647 kV
for gap −/+1%, to 385.782/398.555 kV for phi −/+0.05 eV.
The largest observed absolute relative shift is 1.651%.
There is no general practical stability implied.

![Planar perturbations and shifted roots](planar-sensitivity.png)

### MV-07D · Four-model independent observables

At W, 30 µm, 392.153 kV:

| Model | Current density (A/m²) | Eta | dJ/dV (A/m²/V) |
|---|---:|---:|---:|
| LF | 3.63025e11 | 7.0718 | 6.54650e6 |
| LM | 3.22376e13 | 6.1777 | 5.0785e8 |
| PF | 1.24649e11 | 4.2591 | 1.3538e6 |
| PM | 3.63025e11 | 2.2619 | 2.09385e6 |

LF current equals PM yet its slope exceeds PM by 212.65%.
The maximum internal potential depression is 25.70 kV
(6.554% of Va), at x/d approximately 0.45 on the sampled grid.
LF's flight time is 190.03 fs versus PM's 211.31 fs.
PM's sheet charge magnitude is 0.07671 C/m² versus PF's
0.02438 C/m². Laplace includes no space charge: for LF its
neglected ballistic beam estimate is 0.06899 C/m².
The cathode field error is +76.09%; the anode field error is
−18.74%. Both Laplace branches have the same empty-gap field
profile, so only one is drawn in the figure.

Across all 15 cases, slope error is +184.70% to +233.12%;
the maximum sampled relative potential depression spans
6.205–6.897%. All 15 pass the numerical cancellation-candidate
check at 5% current tolerance while failing the individual
approximations. Numerical checks: max recorded elasticity
step/order change 7.94e-11, max relative cell Gauss-versus-flight
charge residual 3.84e-12, and max 64-versus-128-order G change
4.98e-14. These are consistency checks only.

![Matched current, different planar profiles](planar-profiles.png)

Data: [diagnostics](planar-diagnostics.csv),
[perturbations](planar-perturbations.csv),
[profiles (gzip)](planar-profiles.csv.gz). Profiles archive 8,340
rows, including cell-integrated charge, independent flight charge,
velocity, potential and fields; blank cathode Poisson density
represents the singular endpoint.

### Rounded-tip pilot

The additional six base cases (12 new individual runs) resolve
at lower voltages but remain far from the matching condition:

| Gap (nm) | Nominal base field (V/nm) | Voltage (V) | LF (µA) | PM (µA) | Relative current error |
|---:|---:|---:|---:|---:|---:|
| 5 | 10.5 | 27.016 | 1.695 | 151.336 | 98.880% |
| 5 | 12 | 30.876 | 5.291 | 349.331 | 98.485% |
| 5 | 13 | 33.449 | 9.965 | 538.885 | 98.151% |
| 80 | 10.5 | 64.038 | 3.483 | 225.572 | 98.456% |
| 80 | 12 | 73.187 | 10.585 | 452.167 | 97.659% |
| 80 | 13 | 79.285 | 19.617 | 645.569 | 96.961% |

The 80 nm/13 V/nm base-grid MG solution needed a second
seed (0.4 times Laplace unconverged; 0.15 times converged).
Its same-law FN vacuum error is 3.22%, while MG vacuum error
is 195.96%; both were independently solved. LF/PM current
mismatch is 96.96%; first-ring field differs by 18.81%,
effective area by −12.19% and cap-spot RMS by −14.38%.
Thus a fixed-law FN vacuum pass at 5% does not justify
Laplace+FN as a cross-law substitute. No sampled base pair
passes even the 20% combined tolerance.

The selected new mesh-64 check was attempted but **not completed**
within the reference campaign. FN reported 18,981.082 nA for its
charged current in the solver log; the complete paired record was
not persisted because the MG branch was still running when the
long calculation was interrupted. The comparison is marked
unresolved (dotted vertical mark in the figure); no derived
mesh-64 field, charge, current error or convergence estimate is
invented. The previous mesh-64 comparisons at 8 and 9 V/nm remain
valid archive controls. The 13 V/nm result is therefore strictly
a base-grid pilot, not a fully qualified high-field negative result.
To retry the complete check, omit MV07CD_BASE_ONLY or use the
separate refinement option. The archive comprises 18 resolved
pairs and one explicitly incomplete refinement attempt.

![Rounded-tip cancellation screen](tip-cancellation.png)

Data: [new individual runs](new-tip-runs.csv),
[paired archive and new comparisons](tip-cancellation.csv),
[high-field refinement status](tip-refinement.csv).

## Conclusion

Current cancellation does not imply matching voltage derivatives,
electrostatics, charge, flight times or optical characteristics.
The planar compensation is narrow and model-specific; the studied
4 nm tip shows no comparable compensation at the examined finite
biases. All 35 Python tests passed in the reference environment.
These numerical results support separate observable-specific
checks and independent law/solver decisions in MV-08/MV-09.
Open tasks include a wider geometry/radius/material study with
independent numerical refinements, curved/energy-resolved reference
models, finite collector and thermal physics, and independent
Fortran/experimental validation.
