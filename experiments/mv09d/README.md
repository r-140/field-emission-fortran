# MV-09D · Independent test of joint model selection

## Question

Does the [MV-09C](../mv09c/README.md) current selector transfer to unseen
inputs? If a shortcut meets a current tolerance, can we reuse it for the
differential conductance or the anode spot? What happens if a voltage sweep
chooses a different model at every voltage?

## Design

The [fixed holdout](../../viz/mv09d_design.py) contains twelve combinations
of tip radius (3.2–5.8 nm), gap (13–37 nm), nominal empty first-ring field
(7.3–11.4 V/nm) and uniform work function. Each of the four existing material
settings W_Li, W, Mo and Pt occurs twice. Two cases each use Cu (4.65 eV)
and Ni (5.15 eV), from H. B. Michaelson, [J. Appl. Phys. 48, 4729 (1977),
Table III](https://doi.org/10.1063/1.323539). Cu and Ni are local inputs of
this experiment. W_Li retains the EV-03 assumption of 4.50 eV. Changing the
metal changes only the uniform work function. All shapes are axisymmetric
with H/R = 400.

We also locate two switching points using only the existing predictors
and reserves. The [brackets](brackets.csv) locate the vacuum test for W
at 8.32044 V/nm (5% current budget) and the supply test for Pt at
9.36014 V/nm (10%). Each has controls at log-voltage offsets ±0.0015.
These four targeted controls are reported separately from the holdout.

The [runner](../../viz/mv09d_sweep.py) records two kinds of
[decisions](decisions.csv) before evaluating the forced branches.

- **Guarded** uses the existing lists. Of 48 center calls, 36 fall back to
  energy-resolved emission (ER) with Poisson. The twelve Cu/Ni calls return
  unsupported without a current.
- **Trial** gives the same [selector](../../viz/mv09c.py) a local material
  table and trial eligibility. It keeps both predictor rules, caps, reserves
  and joint budget unchanged. We run 48 center calls plus 16 adjacent
  voltages for the switching test. No trial point enters the public lists.

The selector targets total current only. The test compares the four
branches it can actually select, ER or curved Murphy–Good (MG) with either
Laplace or Poisson. All previous commands and forced models remain available,
including FN and planar MG in MV-09C.

## Reference and scoring

The [paired solves](stencils.csv) use the same voltage for all branches.
Each emission law closes its own charge and trajectories. At each center
we use five voltages Vⱼ = V₀ exp(jh), j = 0, ±1, ±2 and h = 0.0025.
The standard calculation uses 32 cap panels and 6 adaptive groups. We repeat
the four transition controls with 48 panels and 8 groups, retaining the
original voltages. These 20 sets give 200 pairs of Laplace and Poisson
calculations. The iteration tolerance is tightened from 2×10⁻⁴ for live
routing to 2×10⁻⁵ for the stencils.

For each observable X the signed error is X / X(ER, Poisson) − 1 at the
same resolution. [Scores](scores.csv) use live current on the standard
mesh and record its tightened counterpart separately. Fine scores reuse
the standard branch label at the same voltage. A false current acceptance
requires a shortcut and an absolute relative error above its current budget.
The additional 5% conductance and 2% RMS criteria are diagnostic choices
for this study. They play no role in routing.

For a fixed branch the [audit](../../viz/mv09d_report.py) calculates
D(h) = [I(V₀ exp(h)) − I(V₀ exp(−h))] / (2h V₀), then
G = [4D(h) − D(2h)] / 3. The largest |D(h) − D(2h)| / G is 0.060%.
The spot radius is the square root of the current-weighted mean squared
anode radius. The small untraced flank contributes to emitted current
only. We enforce the inherited 0.5% uncovered-flux ceiling.

## Holdout results

| Current budget | Shortcuts / 12 | False current accepts | Max current error | G misses at 5% | Max G error | Max RMS error |
|---|---:|---:|---:|---:|---:|---:|
| 5% | 10 | 0 | 4.469% | 2 | 7.917% | 0.583% |
| 10% | 10 | 0 | 8.966% | 4 | 9.624% | 0.583% |
| 15% | 12 | 0 | 12.769% | 12 | 15.583% | 0.715% |

The 32 shortcuts are repeated decisions on twelve inputs. They provide no
population guarantee. For example, on Mo at R = 3.3 nm, d = 36 nm and
8.7 V/nm, ER + Laplace gives +4.47% current error and +7.92% slope error.
No spot error exceeded 2%. On the four targeted controls, none of ten
shortcuts missed its current tolerance and seven missed the slope criterion.

## Switching near the thresholds

![Fixed currents and trial selections at both transitions](switching.png)

At 43.0845 V on Pt the trial changes from curved MG + Poisson to ER +
Laplace between adjacent voltages. With h = 0.0025, [mixing branches](transitions.csv)
gives **−44.10 nA/V**. Holding the central branch gives +300.27 nA/V
and the ER + Poisson reference gives +273.48 nA/V. Doubling h changes the
mixed value to +121.72 nA/V. A branch jump divided by the voltage interval
can dominate the slope. The apparent negative conductance is a numerical
artifact. We never apply Richardson extrapolation across this jump.

The [refined center probes](fine_probes.csv) keep all four decisions at
their respective target tolerances. Replaying the same branch sequence
on the finer mesh gives −44.24 nA/V at the first Pt point. The largest
[reference shifts](refinement.csv) are 0.484% for current, 0.502% for G
and 0.024% for RMS. Two meshes give a sensitivity check only.

## Cost and scope

[Summary](summary.json) includes setup, probes and any closure in the
elapsed times. Median times were 5.05 s for guarded ER + Poisson, 5.64 s
for trial ER + Poisson and 2.29 s for trial shortcuts. Where both modes
returned currents, the median paired trial/guarded ratios were 1.05
(four reference decisions) and 0.51 (32 shortcuts). These are descriptive
measurements in a six-worker run with fixed call order and shared hardware.

This study withholds inputs from the earlier policy. The reference uses the
same field and transport code, so shared physical errors remain possible.
Keep the existing eligibility lists. For a voltage derivative use one
validated branch over the whole stencil, or compute ER + Poisson throughout.
Fixing the branch removes the jump but does not guarantee slope accuracy.

## Reproduction

Run from the project root after the usual environment setup.

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv09d
bash scripts/experiment.sh mv09d --campaign all --workers 6
```

The default checks the archive and rebuilds the [branch table](branches.csv),
scores, transitions, refinement, summary and figure under
`build/mv09d/archive-report`. The last command reruns the numerical campaign
under `build/mv09d` and requires a C compiler for the existing ring kernel.
[Tests](../../tests/test_mv09d.py) exercise input isolation, corrupt data,
guard behaviour, refinement and the signed derivative.
