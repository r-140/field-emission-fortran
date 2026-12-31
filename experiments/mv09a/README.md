# MV-09A · Choosing the vacuum solver for total emitted current

## Question

How much time can we save by accepting Laplace only when the predicted
current error is small? The [selector](../../viz/mv09a.py) fixes the
emission law throughout a calculation. All previous commands and archives
remain available. This is an opt-in numerical experiment for axisymmetric
metal tips with a uniform work function and a fixed vacuum voltage.

## Using the selector

Run from the repository root with the usual Python environment and C
compiler. Use `bash scripts/experiment.sh setup` if dependencies are missing.

```bash
bash scripts/experiment.sh mv09a --campaign run --mode auto \
    --law energy_resolved --metal W_Li --radius-nm 4 --gap-nm 20 \
    --field-v-nm 8 --tolerance 0.05

bash scripts/experiment.sh mv09a --campaign run --mode laplace --law curved_mg
bash scripts/experiment.sh mv09a --campaign run --mode poisson --law curved_mg
```

The Python entry point is `mv09a.solve(Case(...), mode, tolerance)`.
The default law for the CLI is curved MG. Other choices are `fn`,
`planar_mg` and `energy_resolved`. The output gives the requested and
selected modes, reason, current in nA, fractional estimate when available,
elapsed seconds and Poisson iterations. `unsupported` or `unconverged` returns
no current and the CLI exits with status 2. A failed closure cannot silently
substitute Laplace.

## Physical scope

The [B.6 model](../mv08b6/README.md) sets H/R = 400, launch offset 0.16 nm,
ring softening 0.12 nm, 32 cap panels, 6 flux groups and 12 residence nodes.
Uniform work functions are inherited unchanged from [MV-06](../../viz/mv06_planar.py).
W_Li uses the EV-03 assumption of 4.50 eV. W, Mo and Pt use 4.55, 4.60
and 5.65 eV from [the material table](../../src/materials.f90).
The input field is the nominal empty first-ring field. Dividing it by the
unit-voltage BEM field gives the applied voltage for both solvers.

The numerical domain here is R = 3–6 nm, gap = 10–40 nm and F = 7–9 V/nm
(up to 12 V/nm for Pt). Within this box, the shortcut is enabled only on
the 29 [B.6 conditions](../../viz/mv08b6.py) with their four laws and the
following four additional law-condition pairs tested against fresh solves.

| R (nm) | Gap (nm) | Material | F (V/nm) | Emission law |
|---:|---:|---|---:|---|
| 3 | 10 | Mo | 8.5 | FN |
| 6 | 40 | W | 8.5 | ER |
| 3.5 | 30 | Mo | 8.25 | Curved MG |
| 5.5 | 15 | Pt | 8.15 | Planar MG |

Other in-box combinations use Poisson directly in auto mode. Input
membership comes from the design, independent of stored output values.
All explicitly forced modes bypass the probe.

## Decision rule

1. Compute vacuum emission and trace the adaptive empty-gap rays. Deposit
   their current-weighted residence charges. Use [one B.6 field update](../../viz/mv08b6.py)
   to compute the changed barrier and a diagnostic current I₁.
2. Predict δ₁ = I_L / I₁ − 1. Accept Laplace when δ₁ is finite, nonnegative
   and δ₁ + 0.001 ≤ min(requested tolerance, 0.05). Return the original
   I_L on this path. At the 5% default the cutoff is 4.9%. The 0.1 percentage
   point reserve exceeds the 0.055 point shift observed on selected B.6
   repeats. It is an empirical margin with no guaranteed coverage.
3. Otherwise run the [adaptive Poisson solver](../../viz/mv08b2.py) to
   self-consistency with zero circuit drop. Reasons include a failed probe,
   unexpected sign, exceeded limit, margin, very tight tolerance or an
   unvalidated combination. The reference uses the same law, voltage,
   initialization and convergence guards. Reject invalid residuals.

Only the error in **total emitted current at the chosen law** is tested.
No conclusion about the suitability of that law, beam optics, local fields
or slopes follows from this criterion.

## Benchmark protocol

The [benchmark](../../viz/mv09a_benchmark.py) covers four laws at the B.5
anchor, three B.6 boundary cases, the four additional points above and
one unlisted geometry (R = 4.5 nm, d = 25 nm, Mo, F = 8.2 V/nm, FN).
The unlisted point tests mandatory Poisson fallback. The sample intentionally
includes expensive cases near the boundary and does not represent a workload
distribution.

Each of the three modes runs three times per case, rotating order so that
each runs first, second and last once. All 108 timed calls run serially.
Timing starts before model construction and includes field calibration,
geometry, initial trajectory preparation, the probe when used, and full
fallback. The three modes share the same model setup even for forced
Laplace. Compilation, imports, one warm-up per mode, logging and plots
are excluded. No previously closed solution is reused. Conditions and
timings are in [runs.csv](runs.csv) and [environment.json](environment.json).

[Analysis](../../viz/mv09a_report.py) matches the auto current to the selected
forced result, compares seven overlapping cases with B.6, and checks the
order and completeness of all timings. Each case contributes its median
elapsed time per mode. Speedup is the sum of forced Poisson medians divided
by the sum of auto medians. A ratio below one means auto cost more.

## Results on this machine

| Auto route | Cases | Forced Poisson (s) | Auto (s) | Time saved |
|---|---:|---:|---:|---:|
| Laplace | 6 | 16.177 | 8.897 | 45.0% |
| Poisson | 6 | 26.162 | 27.007 | −3.2% |
| All | 12 | 42.339 | 35.904 | 15.2% |

Five Poisson cases paid for the probe, taking 24.949 s against 24.201 s
for forced Poisson. The sixth was outside the shortcut grid and bypassed
the probe. Small positive and negative differences between individual
timings should be interpreted in light of their spread.

![Three-mode time comparison and speedup](timing.png)

The six Laplace choices were all within 5%. Maximum absolute current
deviation over the live cases was 3.952%. Two cases required Poisson
according to the direct comparison. The four additional Poisson choices
include two conservative estimates, one reserve decision and one excluded
geometry. For example, the curved MG Pt case at R = 3.5 nm, d = 40 nm and
F = 12 V/nm has a 4.911% estimate versus 4.684% direct excess. The reserve
causes a conservative fallback. See [case results](timing.csv) and
[aggregate results](summary.json).

## Separate B.6 replay

The [archived replay](replay.csv) applies the new decision rule to existing
probe outputs for 112 non-anchor B.6 pairs. This measures classifications
without rerunning transport. Some cases also appear in the benchmark.
Do not add these counts to the live cases.

| Requested tolerance | Laplace chosen | False accepts | Unnecessary Poisson | Maximum selected error |
|---|---:|---:|---:|---:|
| 1% | 52 | 0 | 1 | 0.591% |
| 2% | 58 | 0 | 0 | 1.764% |
| 5% | 75 | 0 | 3 | 4.601% |

The [tolerance sweep](tolerances.csv) tests three cutoffs. The reserve uses
evidence from B.6 itself. Zero observed false accepts on this set cannot
establish an error bound on new inputs. The probe and reference also
share the same emission and field discretisation. Further qualification
is needed before broadening the shortcut to new geometries or observables.

## Reproduce

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv09a
bash scripts/experiment.sh mv09a --campaign benchmark
```

The default rebuilds the report from archives under
`build/mv09a/archive-report`. The benchmark runs fresh solves and writes
the raw measurements and report under `build/mv09a`. Timings vary with
hardware and load. The [tests](../../tests/test_mv09a.py) cover routing,
failure handling, archive integrity and rotation of the timing order.
