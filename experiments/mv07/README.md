# MV-07A/B · Can barrier and vacuum-space-charge errors cancel?

## Problem statement

Elementary Fowler–Nordheim (FN) underpredicts the cold planar
Murphy–Good (MG) emission at fixed field because it omits the image
barrier correction. Neglecting beam charge overpredicts the cathode
extracting field at fixed voltage. These effects have opposite signs.
Can their combined current error vanish while both approximations
remain individually invalid?

The [MV audit](../mv-audit/README.md) found no near-match within 20%
among 4,276 matched EV-06A cases. [MV-06](../mv06/README.md) added
continuum current and field error boundaries. This experiment extends
the mathematical planar reference rather than declaring a shortcut
valid solely because currents match.

## Objective

At common gap, work function and voltage, retain all four predictions:

| | Elementary FN | Planar cold MG |
|---|---|---|
| Laplace | LF | LM |
| Self-consistent Poisson | PF | PM |

Locate zeros of G = log(LF/PM), refine all detected 1/5/10/20%
relative current tolerance intervals, report no-root cases and
truncation, and compare the two error decompositions:

    G = log(LF/LM) + log(LM/PM)
      = log(LF/PF) + log(PF/PM).

The interaction is log(PM/PF) − log(LM/LF). Zero interaction is
recovered in the zero-charge limit. Log values are of positive
current densities in A/m²; relative error is abs(expm1(G)), not
abs(G). At the same geometry the current ratios are identical to
the density ratios.

## Theory

The classical exact transport branch is unchanged from
[EV-06A](../ev06/README.md). In the high-voltage extension, energy and
momentum satisfy

    e V = (gamma − 1) m c²
    p(V) = m c sqrt(a (2+a)), a = e V/(m c²)
    v(V) = c sqrt(a (2+a))/(1+a).

For a steady one-dimensional beam J > 0, rho = −J/v, so
V'' = J/(eps0 v). Since dV/v = dp/e, integrate the Poisson equation:

    F(V)² = Fc² + 2 J p(V)/(eps0 e).

Writing F_L = Va/d, theta = Fc/F_L, U = V/Va,
S = 2 J p(Va)/(eps0 e F_L²) and h(U) = p(Va U)/p(Va),
the normalized gap equation is

    integral_0^1 [theta² + S h(U)]^(-1/2) dU = 1.

Use J = J_emission(theta F_L) independently for FN and MG.
The substitution U = t⁴ regularizes the cathode endpoint.
At low voltage h → sqrt(U), yielding the classical Child–Langmuir
branch. At zero cathode field with imposed flux,
S_CL = [integral_0^1 h(U)^(-1/2) dU]².
In the ultrarelativistic limit h → U, S_CL → 4,
J_CL → 2 eps0 c Va/d². See the [theory derivation](../../docs/theory/electrostatics/poisson.md).

**Independent inverse for a coincidence:** at each nominal field,
solve log J_MG(theta F_L) = log J_FN(F_L). In the classical branch
invert the exact j(theta) relation to determine the matching gap.
In the relativistic branch the normalized integrated width strictly
decreases with gap at fixed field, theta and current: p(F_L d U)
increases with d. Invert this monotone equation for d, independently
of the forward fixed-gap four-model root. This checks both the bias
root and the continuous coincidence locus.

## Experimental design

- Four inherited uniform work-function inputs in eV from
  [MV-06A](../mv06/README.md): W_Li 4.50, W 4.55, Mo 4.60, Pt 5.65.
  These are effective model assumptions, not newly measured values.
- **Classical domain:** the 11 MV-06 gaps 5–10,000 nm,
  nominal F from 0.25 to 8 V/nm, clipped at Va ≤ 5 kV.
  The original EV-06A and MV-06 data remain archived.
- **Ideal relativistic extension:** gaps 5, 20, 100, 500, 1000,
  2000, 5000, 10000, 15000, 20000, 30000, 50000, 80000, 100000,
  200000, 500000, 1000000 nm. Scan 0.25 V/nm to the smaller of
  1 MV/d and nominal SN scaled field f = 0.95.
  The 1 MV ceiling and f limit are study bounds, not asserted
  practical operating limits.
- On both domains, use 41 and 81 independent field samples per
  fixed gap. Refine local extrema, including a possible tangency,
  and bracket/refine zero and tolerance crossings with direct solves.
  Multiple sampled crossings are retained; report interval edges
  truncated by voltage or barrier domain. Finite scans do not
  prove absence of arbitrary narrow roots in an unexamined model.
- Check every exact root using the inverse-gap equation, twice the
  relativistic quadrature order, adaptive gap-length and charge
  balance. Separately solve the EV-04C energy-resolved semiclassical
  emission law in Poisson at each exact root.
- Local sensitivity pilot: ±1% voltage, ±1% gap at fixed voltage,
  and ±0.05 eV work function at fixed voltage and gap. Blank
  perturbation values are outside the chosen domain, not zero error.

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m unittest discover -s tests -v
bash scripts/experiment.sh mv07
```

All calculations use the existing Python numerical workflow.
NumPy and SciPy are now explicit requirements; the system Python
need not be modified.

## Implementation

- [Relativistic branch](../../viz/mv07_transport.py): first-integral
  quadrature, stable weak-screening residual, independent charge check,
  classical and ultrarelativistic space-charge-limited limits.
- [Comparison/search driver](../../viz/mv07_planar.py): reuses
  [EV-06 planar transport and emission](../../viz/ev06_planar.py)
  and [EV-04C supply](../../viz/ev04c_supply.py); no changes to
  earlier solvers or emission laws. Detects sampled extrema, roots
  and tolerance windows, records both signed error paths and
  candidate flags for each tolerance.
- [Plots](../../viz/mv07_report.py).
- [Tests](../../tests/test_mv07.py): relativistic energy, both
  CL limits, finite-emission classical limit, conservation,
  independent quadrature, absence of interaction in weak charge,
  inverse roots, domain masks, tangency, hidden double crossing,
  and asymmetric relative-error interval endpoints.

## Assumptions and trade-offs

Ideal infinite planar plates and uniform work function, stationary
electrostatic potential, collisionless longitudinal beam,
zero injection energy. No finite emitter area/edge effects,
gate, reflection, breakdown, temperature, material evolution,
transverse magnetic dynamics or circuit feedback. Current densities
at the formal matches are extremely high. The model does not
establish that a real cathode could sustain them.

At nominal scaled field near 0.95, Laplace MG is only a comparative
historical formula: its energy supply approximation is not proven
accurate there. At the smaller actual Poisson MG cathode field,
EV-04C provides a separate energy-resolved semiclassical comparator,
not an experimental ground truth. The relativistic transport equation
has mathematical checks, but no independently compiled Fortran
or experimental high-voltage validation in this experiment.
Do not merge the ideal extension into a production validity map.

## Results

112 fixed-gap cases, 9,072 sampled matched comparisons,
448 tolerance records and 15 exact roots:

| Material | Classical roots | Ideal relativistic roots | Representative gap (µm) | Matching voltage (kV) |
|---|---:|---:|---:|---:|
| W_Li | 0 | 3 | 50 | 608.405 |
| W | 0 | 3 | 30 | 392.153 |
| Mo | 0 | 4 | 20 | 277.711 |
| Pt | 0 | 5 | 10 | 203.825 |

At the examined classical fixed gaps, minimum absolute current
mismatches are 98.197%, 98.306%, 98.403%, and 99.080%, respectively.
No classical pass at 20%. The inverse classical locus at F ≤ 8 V/nm
is far outside that bounded domain (for W_Li, at least about
19 mm on the sampled locus, requiring at least about 154 MV in
the *formal nonrelativistic extrapolation*, not physical predictions).

The independent relativistic locus reaches its smallest sampled
matching voltage at the chosen f=0.95 ceiling: W_Li 282 kV, W
274 kV, Mo 266 kV, Pt 159 kV. These locus endpoints need not lie
at one of the selected fixed gaps.

![Coincidence locus in the ideal extension](match-locus.png)

### Four-model comparison at W, 30 µm

| Model | Current density (A/m²) |
|---|---:|
| LF | 3.63025e11 |
| LM | 3.22376e13 |
| PF | 1.24649e11 |
| PM | 3.63025e11 |
| Poisson + energy-resolved semiclassical | 3.60066e11 |

Here the two main log terms are −4.48642 and +4.48642. MG vacuum
current error is +8780.3%; FN vacuum current error is +191.2%;
the MG cathode-field error (relative to Poisson field) is +76.09%.
The nominal elementary FN prediction nevertheless equals PM.
Transmitted current is about 61.3% of the relativistic imposed-flux
CL limit; this is not saturated CL transport. The anode speed is
about 0.825 c, so classical transport extrapolation is unsuitable
(the classical G evaluated formally at this voltage is −0.07849).
Both emission and electrostatic approximations fail separately;
the combined agreement must not be used as evidence of correct
field, charge or optical predictions.

At all 15 roots LF and PM agree by construction; LF exceeds the
separately self-consistent energy-resolved Poisson current by
0.767–1.082%. This is a new comparison of mathematical emission
models, not a direct validation of real emission. At the same MG
cathode field, MG differs from energy-resolved supply by about
8–10%; charge feedback reduces the difference in the self-consistent
currents.

![Four laws and relative-error window](cancellation-window.png)

### Tolerance intervals and local sensitivity

For W at d=30 µm:

| Tolerance | Lower voltage (kV) | Upper voltage (kV) | Width (kV) |
|---:|---:|---:|---:|
| 1% | 391.335 | 392.965 | 1.631 |
| 5% | 388.009 | 396.165 | 8.157 |
| 10% | 383.720 | 400.057 | 16.337 |
| 20% | 374.652 | 407.514 | 32.862 |

At this root, ±1% voltage changes mismatch to −4.74%/+4.88%;
±1% gap at constant voltage to +4.38%/−4.19%;
±0.05 eV work function to +8.15%/−7.53%.
The cancellation window is sensitive to small material or bias
changes; do not identify a wide domain from a single equality.
The complete table preserves all no-pass intervals and domain
truncation. There are 16, 17, 17 and 21 pass intervals in the
ideal extension for the four tolerances, including near-match
intervals without a zero in the examined voltage window.

All 15 roots passed the inverse and independent transport checks:
max absolute G residual about 1.71e-13, relative inverse gap
difference 3.73e-13, 64/128-order G difference 5.69e-14,
adaptive normalized width residual 7.78e-15 and relative
Gauss/flight-charge residual 4.45e-16. These establish numerical
consistency within this model, not physical accuracy. All 26
Python tests passed in the reference environment.

Data: [case summaries](cases.csv), [roots and sensitivities](roots.csv),
[tolerance windows](intervals.csv), [root validation](checks.csv),
[match locus](match-locus.csv), [matched sample grid (gzip)](samples.csv.gz).

## Conclusion

The original hypothesis holds in the ideal relativistic planar model:
two individually large errors with opposite signs can cancel in total
current. It does not hold within the examined classical MV-06 domain.
MV-07C/D must investigate stability and separate field, charge, slope
and geometry observables before any model-selection recommendation.
Physical high-voltage and finite-emitter validation remain open.
