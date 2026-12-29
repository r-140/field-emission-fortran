# EV-06D · Independent numerical acceptance

## Problem definition and goal

A converged nonlinear Poisson/trajectory iteration does not certify
spatial mesh, trajectory integration or launch/source quadrature.
Keep the original EV-06D 10 nA references unchanged, complete the
2/10/50 nA base matrix, and reproduce the scalar acceptance criteria
at the two extreme gaps (5 and 80 nm) for all three laws at 10 nA.

## Experiment description

Independently vary one numerical control with all other numerical
settings frozen. Three levels per study, including the shared
64/12/0.12/2e-4 reference:

| Study | Three levels | Meaning of decreasing refinement parameter |
|---|---|---|
| grid | 32, 64, 96 cap panels | 1/n (all original cathode panel subdivisions scale with n) |
| trajectory | 0.24, 0.12, 0.06 | DOP853 maximum dimensionless scaled time step |
| launch | 6, 12, 24 | 1/number of cap launch groups |
| iteration | 8e-4, 2e-4, 5e-5 | relative nonlinear tolerance (position threshold scaled proportionally) |

Launch distance 0.16 nm, softening 0.12 nm, 16 residence-time quadrature
nodes, and requested adaptive ODE tolerance 1e-7 remain fixed. The
existing energy-error fallback may tighten the adaptive tolerance as
needed. The normalized time $t/t_{\rm guess}$ is not a step in fs.
Launch groups are the same count in the grid study, but the chosen
representative panels can shift slightly with resolution.
All applied terminal crossing biases and the current laws remain fixed.

The two finest levels are compared by the existing
[acceptance runner](../../../scripts/ev06d_convergence.py):
5% relative change in emitted and collected current and 1% in
the apex field (first cap panel, as in EV-06D). In addition, compare
cap-field, flight-time and impact-radius profiles using relative L2
norms on a common normalized meridional index. Flight/impact samples
are interpolated on the group index, i.e. approximate common angular
positions; these profile norms are diagnostics, not the scalar checker
criteria. The flux-balance residual checks the represented
$I_g\,dt/e$ residence quadrature identity, not a local PDE continuity
norm. Collected current is only the cap-group flux whose trajectories
hit the anode; the small unrepresented flank flux is not counted as
collected.

## Implementation and reproduction

[ev06d_independent.py](../../../viz/ev06d_independent.py) performs real
solver runs, saves each unique configuration, and exports the checker
contract; the shared base point is calculated once for each physical
case, then referenced in the four studies. Failed/missing cases never
count toward acceptance. The optional native ring evaluator was used.
[ev06d_transport.py](../../../viz/ev06d_transport.py) exposes independent
controls and an optional final diagnostic callback; default settings
are unchanged. The source fingerprint in the archived CSV records
the actual local solver revision and backend; a different checkout or
backend needs a fresh output directory.

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev06d_independent.py \
    --native --workers 4 --gaps 5 80 --levels 10 \
    --laws planar_mg curved_mg energy_resolved
python3 scripts/ev06d_convergence.py \
    --input build/ev06d-independent/convergence.csv \
    --output build/ev06d-independent/runner-report.json
```

The driver can be extended with other existing gaps or levels, or run
without the optional C evaluator. Exact resume requires the same
source fingerprint and backend. The archived [convergence.csv](convergence.csv)
omits only the large profile-array strings; all scalar measurements
are unchanged. Full raw unique runs including arrays are in
[raw.csv.gz](raw.csv.gz).

Re-evaluate the delivered measurements without re-running Poisson:

```bash
python3 scripts/ev06d_convergence.py \
    --input experiments/ev06d/independent/convergence.csv \
    --output build/ev06d-independent-recheck.json
```

## Results

All **54 unique solver configurations** resolved; sharing six base
points gives 72 checker rows, i.e. **24/24 independent studies passed**.
The full base grid is also complete: 72/72 combinations of eight gaps,
three current levels, and three laws
([base extension](../validation/README.md)).

Maximum absolute relative difference of the two finest levels,
over both gaps and all three laws:

| Study | Emitted current | Collected current | Apex field |
|---|---:|---:|---:|
| Grid 64 vs 96 | 0.19482% | 0.19482% | 0.05396% |
| Maximum step 0.12 vs 0.06 | 0.000000775% | 0.000000775% | 0.0000000525% |
| Launch groups 12 vs 24 | 0.04561% | 0.04561% | 0.43428% |
| Iteration tolerance 2e-4 vs 5e-5 | 0.001235% | 0.001235% | 0.000288% |

Maximum last-pair profile L2 changes are 0.199% for cap field,
3.465% for flight time and 4.326% for impact radius (all in the
launch-group study). Maximum represented quadrature flux-balance
residual is 4.38e-16; maximum unrepresented flank fraction 7.86e-5.

[Checker report](runner-report.json) · [Coverage-aware report](acceptance.json)
· [Coverage](coverage.csv) · [Profile differences](profile-differences.csv)

## Assumptions and conclusion

The selected independent **scalar** acceptance is complete for the
two extreme gaps and one measured crossing level, across all three
laws. No claims are made about the formal asymptotic order,
all operating points' independent refinement, or the continuum limit.
The combined 128-panel control also changes launch/softening and
time quadrature; it is a separate source-model sensitivity exercise,
not a prerequisite for the independent fixed-source acceptance.
It has not been completed in this archived reference. The two
prior doubled-time-node controls remain recorded in the
[base validation report](../validation/README.md). Microscopic
injection, separate launch/softening sensitivity and possible
multiple streams remain open.
