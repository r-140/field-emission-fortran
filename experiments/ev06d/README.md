# EV-06D · Self-consistent Poisson and electron trajectories

## Problem statement

[EV-06B](../ev06/README.md) recomputes the space-charge potential and
residence times, but uses directions and positions from the empty-gap
trajectories. A small field deficit does not by itself establish the
accuracy of this approximation: the beam may spread or focus in the
charged field, changing the source of Poisson's equation.

## Objective

Retain the EV-02 geometry, three EV-05 emission laws and no-fit circuit.
Replace only the frozen transport paths with stationary, classical
trajectories re-integrated in the current charged potential. Compare
like-for-like predictions with the saved EV-06B results on the same
geometry, voltage, mesh, group count, launch offset and source
regularization. Do not treat a difference to experiment as an adjustable
parameter.

## Short theory

See [EV-06 theory](../../docs/theory/electrostatics/tip-space-charge.md).
Let a source group g emit current magnitude $I_g$. At a set of
Gauss–Legendre time nodes on its trajectory, the expected number of
electrons represented by node k is $q_k=I_g\Delta t_k/e$. These weights
generate a nonpositive vacuum charge distribution through regularized
axisymmetric ring Green functions. The original boundary-element matrix
restores the potential on the cathode; opposite anode images fix the plane
potential. With the same circuit relation as EV-05, the field and the
emission barrier are evaluated again.

Unlike EV-06B, integrate in both meridional coordinates in the updated
potential:

$$
\frac{d\mathbf x}{dt}=\mathbf v,\qquad
m_e\frac{d\mathbf v}{dt}=e\nabla V(\mathbf x).
$$

Start from the same classical launch offset, normal velocity and
kinetic energy $eV(\mathbf x_0)$ as EV-06B. Integrate until the first
anode crossing. The charge, deposition positions, flight times and total
current are relaxed together. The iteration is self-consistent only when
the new source positions and weights as well as emission and flight
times reproduce the previous state. One pass of trajectory integration
does not suffice.

## Experiment description

Use the eight gaps from Li et al. (2025) ([article](https://doi.org/10.1038/s41467-025-60607-6))
and the terminal voltage at each previously stored 2, 10 and 50 nA
crossing. The driver supports all 72 base combinations, with the three
laws calculated independently:

1. Planar Murphy–Good.
2. Curved Murphy–Good (both anode and sphere image approximation).
3. Energy-resolved curved WKB + Kemble.

The same microscopic barrier and conical-flank MG contribution are
retained. The 64-panel, 12-path, 16-node base mesh uses the EV-06B launch
offset 0.16 nm and regularization 0.12 nm. Optionally recompute the
128-panel, 24-path, 32-node controls at 5 and 80 nm, 10 and 50 nA, with
0.08 nm launch and 0.06 nm regularization; these are combined numerical
and source-model changes, not separate asymptotic refinement.

The prior frozen-path current is allowed as a numerical warm start,
never as a target. The test suite also compares an independent
zero-charge start to this initial guess. A failed trajectory, returning
electron, nonpositive transport energy, missing significant current,
or unconverged fixed point is flagged rather than scored as a current.

## Implementation

- [ev06d_transport.py](../../viz/ev06d_transport.py): analytic ring
  potential gradients; BEM induced surface-charge solution using a
  reusable LU factorization; vectorized DOP853 Newton integration; actual
  anode flight time and source nodes; stationary fixed-point iteration.
- [ev06_tip.py](../../viz/ev06_tip.py): unchanged emission formulas
  exposed through a shared local-field evaluator. EV-06B retains its
  original fixed-path iteration and results.
- [ev06d.py](../../viz/ev06d.py): matched comparison with EV-06B reference
  rows, numerical diagnostics, optional refinement and parallel gap
  calculations. Values for invalid rows are left blank in CSV.
- [test_ev06d.py](../../test/test_ev06d.py): ring gradient finite
  differences, exact anode boundary, planar Laplace and Child–Langmuir
  flight times, zero-charge field, cathode response, and an independently
  seeded coupled solve.

From repository root, after EV-06:

```bash
bash scripts/experiment.sh setup
.venv/bin/python -m pip install -r experiments/ev02/requirements.txt
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s test -p 'test_ev0[23456]*.py' -v
bash scripts/experiment.sh ev06d
```

The shell action runs all base points. The more expensive finer controls
are opt-in. The independent Python runner also accepts subsets:

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev06d.py --levels 10 --workers 4
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev06d.py --gaps 5 80 --levels 10 --refine --workers 4
```

Select `--output` to avoid overwriting separately scored runs. The
moving-path solver is Python/SciPy, not a new Fortran Poisson solver.

## Assumptions and compromises

- Stationary, axisymmetric, nonrelativistic, collisionless mean-field
  transport; every represented cap group must reach the anode.
  The beam source is regularized; the solution is self-consistent
  with that source model, not an exact singular particle solution or PIC.
- As in EV-06B, the charge model omits the unresolved surface-to-launch
  segment and the weak conical-flank emission. The latter remains in
  the total current and circuit feedback; reject the run if it accounts
  for more than 0.5% of emitted current. No new cathode or material
  parameters have been fitted.
- Keep the existing approximate normal WKB path, work function,
  single-electron image interaction and energy-resolved supply. The
  beam charge must not double count the microscopic image term.
- The Newton integrator independently checks energy conservation and
  retries with smaller tolerance if required. The cathode is enforced
  at BEM collocation points, not analytically on the entire
  discretized contour. Dense trajectory samples are checked for
  cathode collision; this is not a certified intersection bound.
- The nonlinear fixed-point tolerances are relative charge, current and
  flight-time residuals below $2\times10^{-4}$ and maximum source-node
  displacement below 1% of the source softening length. The regularized
  electron count is independently compared with $\sum_g I_g\tau_g/e$.
  These tolerances do not certify microscopic transport accuracy.
- True discrete electron dynamics, finite launch energy distributions,
  multiple streams/virtual cathodes and the thermal or semiconductor
  supply models remain outside this benchmark. Use a transport model
  that supports those effects instead of forcing this stationary branch.

## Results

The simulation outputs the three separate ratios: moving/frozen,
moving/Laplace, and moving/measured. The first is a controlled comparison
of transport algorithms using the same emission law, not the experimental
error. The last must not be used to fit the numerical path parameters.

### Matched 5 nm check at the measured 10 nA crossing

All three laws converged, with 4 outer iterations from the EV-06B seed.
Currents below are in µA at the same terminal voltage (27.492 V), not
at a voltage refitted to reproduce the experiment.

| Law | EV-05 Laplace + circuit | EV-06B fixed paths | EV-06D re-traced paths |
|---|---:|---:|---:|
| Planar MG | 195.872 | 146.610 | 146.614 |
| Curved MG | 76.227 | 65.284 | 65.284 |
| Energy-resolved | 66.230 | 58.023 | 58.023 |

The corresponding maximum coordinate shifts of the representative path
nodes relative to empty-gap paths are 0.188, 0.063 and 0.056 nm. The
current difference is smaller than the fixed-point tolerances: do not
interpret its sign as a resolved enhancement or suppression. A small
change in total current need not imply unchanged trajectories.

### Reference sweep: all eight gaps at the measured 10 nA crossing

![Re-traced and fixed-path comparison](comparison.png)

The checked-in Python reference covers 24 combinations (8 gaps × 3
laws). Reproduce it with `viz/ev06d.py --levels 10`; the full base
2/10/50 nA grid and finer controls are implemented but were not executed
to completion in the reference run. They must be run before generalizing
this comparison to all EV-06 points.

| Law | Maximum absolute moving/frozen current change | Largest representative path-node shift (nm) | Median moving / measured |
|---|---:|---:|---:|
| Planar MG | 0.01765% | 2.782 | 11,595.76 |
| Curved MG | 0.00557% | 1.019 | 4,641.24 |
| Energy-resolved | 0.00356% | 0.919 | 4,168.76 |

All 24 rows converged, with maximum relative charge residual
5.71×10⁻⁵, current residual 1.44×10⁻⁵, flight-time residual 2.91×10⁻⁵
and maximum residual displacement 0.001154 nm (limit 0.0012 nm).
The maximum independently evaluated kinetic-energy error relative to
the circuit-corrected vacuum voltage is 8.85×10⁻⁶. The maximum
induced-charge cathode collocation residual is below 9×10⁻¹⁶ V;
maximum residence-time charge-balance residual is below 5×10⁻¹⁶.
The fraction of emitted current with unrepresented flank transport is
below 0.0078%. These are numerical diagnostics for the discrete model,
not independent physical error bounds. See the [complete point table](nanogap.csv)
and [summary](summary.csv).

## Conclusion

Re-tracing the beam changes some representative trajectories by
nanometers, yet at the eight 10 nA crossing voltages it changes the
model current by less than 0.018% for every law. These differences are
comparable to or smaller than the iterative tolerance; their signs
are not quantitatively resolved. Within the stationary, regularized
cap-beam approximation and tested domain, the EV-06B conclusion is
robust against allowing the classical paths to bend. The energy-resolved
law still overpredicts measured current by a median factor of about
4,169. This is not a reason to remove Poisson screening altogether:
the comparison here is moving Poisson versus frozen Poisson, not
Poisson versus Laplace. Full-grid and independent launch/mesh refinement,
and microscopic/discrete transport, remain necessary before certifying
an automatic solver-selection rule.

## Extended numerical validation

The [complete base extension](validation/README.md) records 72/72 points. The
[independent acceptance](independent/README.md) records 24/24 passing
three-level studies at 5 and 80 nm, 10 nA, all three laws. The original
checked-in 24-row reference above is unchanged.
