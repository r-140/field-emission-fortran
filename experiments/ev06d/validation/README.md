# EV-06D · Extended convergence checks

## Design

Retain the original 24 checked-in SciPy 10 nA rows in
[../nanogap.csv](../nanogap.csv). Extend to 2 and 50 nA at all eight gaps,
and reproduce the EV-06B matched combined refinement at 5 and 80 nm,
10 and 50 nA, all three emission laws. The fine case uses 128 cap panels,
24 trajectory groups, 32 Gauss residence-time nodes, .08 nm launch
and .06 nm source softening, versus 64/12/16/.16/.12 at base.
The fine ODE rtol is 5×10⁻⁸ instead of 10⁻⁷.

The combined refinement compares numerical and source-model changes;
it does not establish an independent asymptotic convergence order.
An additional one-factor runner varies mesh, group count, time nodes,
ODE tolerance, launch or softening independently for the energy-resolved
law at the extreme gaps, 10 nA. Changing launch or softening probes source
model sensitivity, not merely numerical precision.

## Optional acceleration

[viz/native/ring_field.c](../../../viz/native/ring_field.c) evaluates
the same direct ring potential and derivatives using the arithmetic-
geometric mean for complete elliptic integrals. [ev06d_native.py](../../../viz/ev06d_native.py)
compiles it with an available C compiler. It changes neither the physical
source nor surface quadrature. The original SciPy evaluator remains
the default and no C compiler is required for it. Native use is
explicitly marked in the validation rows. The [native tests](../../../test/test_ev06d_native.py)
compare signed-radial/axial gradients and potential, including near-axis
and near-source evaluations, and the same coupled current with both evaluators.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev06d_validation.py \
    --native --workers 4
# Resume complete gap batches from the same output directory, or use
# --part refinement / --part base and a separate --output directory.
# Omit --native to use the original SciPy field evaluator.

OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev06d_controls.py \
    --native --cases time32 --workers 2
# Omit --cases for all one-factor controls.
```

Each new run preserves the prior 10 nA reference, and records the
resolved/failed status instead of inventing current values for a failure.
Check the numerical residuals before using a current or interpreting
a very small moving/frozen difference.

## Results

**Completed base matrix.** The immutable 24 base 10 nA rows use SciPy.
Another 48 base rows at 2 and 50 nA use the optional native evaluator.
All 72 have resolved fixed points. The combined 128-panel
refinement changing source parameters is not complete. The separate
[three-level independent acceptance](../independent/README.md) passed 24/24
studies at the two extreme gaps and 10 nA across all three laws.

| Law | Resolved base rows | Maximum absolute moving/frozen current difference |
|---|---:|---:|
| Planar MG | 24 | 0.038695% |
| Curved MG | 24 | 0.013165% |
| Energy-resolved | 24 | 0.010165% |

[Base reference rows](nanogap.csv) · [Summary](summary.csv)

![Reference comparisons at 10 nA](comparison.png)

The independent doubled residence-time quadrature (16 to 32 nodes)
was run at 5 and 80 nm for the energy-resolved law, using the native
evaluator and the corresponding SciPy base references. The current changes
were +0.000154% and −0.05639%, respectively. [Raw controls](controls.csv).
This is a two-level control of residence-time integration, not an
independent trajectory integrator or three-level convergence study.

To resume the supplied complete base rows for the separate combined source sensitivity without recomputing them, initialize an
output directory only if it does not already contain results:

```bash
mkdir -p build/ev06d-validation
cp -n experiments/ev06d/validation/nanogap.csv build/ev06d-validation/
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev06d_validation.py \
    --part base --native --workers 2
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev06d_validation.py \
    --part refinement --native --workers 2
```

The optional C evaluator changes neither the emission law nor the source
model. Omit `--native` and use a separate output directory for an all-SciPy
reproduction. Each completed gap/mesh batch is saved. The previously added
[convergence acceptance runner](../../../docs/experiments/ev-06/ev-06d-convergence-runner.md)
accepts the separate [independent studies](../independent/README.md), not these
two-level or simultaneously refined data. The selected fixed-source scalar
acceptance is complete; combined source sensitivity and wider independent
operating-point coverage remain open.
