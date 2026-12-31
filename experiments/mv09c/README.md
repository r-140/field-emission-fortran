# MV-09C · Joint choice of emission law and vacuum solver

## Question

Can we spend one current-error budget across both decisions? Does a match
between Laplace + elementary Fowler–Nordheim (FN) and Poisson + energy-resolved
emission (ER) indicate cancellation of large errors? Would the two models
then agree on voltage response, surface emission and beam size?

## Using the selector

```bash
bash scripts/experiment.sh mv09c --law auto --solver auto --tolerance 0.05
bash scripts/experiment.sh mv09c --metal W_Li --radius-nm 6 --gap-nm 40 \
    --field-v-nm 7 --tolerance 0.10
bash scripts/experiment.sh mv09c --law fn --solver laplace
bash scripts/experiment.sh mv09c --law energy_resolved --solver poisson
```

All combinations of `fn`, `planar_mg`, `curved_mg`, `energy_resolved` with
`laplace` and `poisson` remain available. Either argument may be `auto`.
Both automatic choices target total current relative to ER + Poisson.
With one forced argument only the other approximation is assessed at
the fixed choice. With both forced there is no tolerance claim. The JSON
output records scope, reasons, predicted costs and actual selected model.
An unsupported or unconverged result has no current and CLI exit status 2.

[MV-09A](../mv09a/README.md) and [MV-09B](../mv09b/README.md) retain their
input and eligibility checks. H/R = 400, radius 3–6 nm, gap 10–40 nm,
nominal empty first-ring field 7–9 V/nm (up to 12 V/nm for Pt). Unlisted
in-domain inputs fall back to the reference for unqualified choices.
Material values follow [MV-06](../../viz/mv06_planar.py). W_Li uses the
EV-03 assumption of 4.50 eV. Uniform W, Mo and Pt use 4.55, 4.60 and
5.65 eV from [the material table](../../src/materials.f90).

## Joint rule

Write m for the law, S for the solver, P for Poisson and E for ER.

$$
\frac{I_{m,S}}{I_{E,P}} =
\frac{I_{m,P}}{I_{E,P}}\frac{I_{m,S}}{I_{m,P}}.
$$

The [selector](../../viz/mv09c.py) evaluates the law first. At up to 5%
tolerance it uses ER. For looser budgets it can select curved MG via the
first-ring supply estimate plus 0.002, with the MV-09B law limit of 15%.
Let the charged law cost be a (zero for ER). The remaining relative
vacuum budget is (t − a)/(1 + a). MV-09A separately caps that allowance at
5% and adds its 0.001 reserve to the single-charge-update estimate.
With b the accepted vacuum cost (zero for Poisson), the estimated joint
cost is a + b + ab. Opposite signs never increase the available budget.
A failed automatic law shortcut triggers a fresh reference attempt.
These estimates are empirical. The product identity is exact, but the
first-ring and one-step predictors are not rigorous upper bounds.

## Matched comparison

[87 live selections](automatic.csv) cover the 29 [B.6 conditions](../mv08b6/README.md)
at three tolerances. The [audit](../../viz/mv09c_report.py) checks each
current against the corresponding forced B.6 branch, then scores it against
ER + Poisson. It also replays the two separate selectors with each given
the full tolerance, including their original individual caps. The same
B.6 data informed the earlier policies. This is a regression study,
with independent transfer testing reserved for MV-09D.

| Budget | ER + L | ER + P | Curved MG + L | Curved MG + P | Max error | Over budget, joint / separate |
|---|---:|---:|---:|---:|---:|---:|
| 5% | 21 | 8 | 0 | 0 | 4.601% | 0 / 0 |
| 10% | 13 | 8 | 6 | 2 | 9.179% | 0 / 2 |
| 15% | 0 | 0 | 14 | 15 | 13.650% | 0 / 2 |

For example, at R = 6 nm, gap 40 nm, W_Li and 7 V/nm, separate 10%
decisions would choose curved MG + Laplace and overshoot by 11.63%.
The joint rule retains Poisson and the overshoot is 9.06%.
[Selection details](selection.csv) show the remaining allowance.
The policy prioritizes accuracy over finding the fastest eligible pair.
Parallel campaign timings include resource contention.

## Distinguishing cancellation from a match

[Decomposition](decomposition.csv) covers all eight branches at each of
the 29 matched inputs. It records both paths in signed natural logarithms.
The first changes law at Poisson and then solver at that law. The second
changes solver at ER and then law at that solver. Their sums must match.
The interaction is the change in the log vacuum correction between laws.

A masked 5% failure requires the combined current to pass, both isolated
shortcuts (m + P, E + S) to miss the reference tolerance and opposing
terms on the first path. None met this definition. This does not exclude
cancellation elsewhere, including the separate [MV-07 planar study](../mv07cd/README.md).

### A targeted crossing on Pt

The [sweep](../../viz/mv09c_sweep.py) solves log(I_FN,L / I_ER,P) = 0 for
R = 3 nm, d = 10 nm, φ = 5.65 eV. This diagnostic intentionally explores
6.6–6.8 V/nm **outside the automatic domain**. It does not enable a
shortcut. Each evaluation recalculates the ER beam. Both resolutions
use the same N = 32 field-to-voltage calibration. The two roots are
located independently. [Root trials](root_trials.csv) include direct
checks 0.001 V/nm on either side. [Tight repeats](tight.csv) reclose
FN and ER at the root voltages with iteration tolerance 10⁻⁸.

| Cap panels / groups | Nominal F (V/nm) | Voltage (V) | Matched current (nA) |
|---|---:|---:|---:|
| 32 / 6 | 6.785642 | 19.335435 | 0.211942 |
| 48 / 8 | 6.784730 | 19.332837 | 0.211648 |

At the first crossing the ER Laplace excess is about +0.000495% and
the FN Poisson error is −0.000330%. Both isolated errors are tiny.
The equality is a local coincidence in a weakly charged beam. It does
not demonstrate cancellation of large space-charge and barrier errors.

![Voltage response and surface emission near the matching current](crossing.png)

| Observable at 19.335435 V | FN + Laplace | ER + Poisson |
|---|---:|---:|
| Total current (nA) | 0.211942 | 0.211942 |
| dI/dV (nA/V) | 0.17838 | 0.27739 |
| First-ring density (MA/m²) | 16.89 | 25.67 |
| Anode RMS radius (nm) | 9.848 | 7.319 |

The differential conductance is 35.69% lower and the RMS radius 34.56%
larger for FN + Laplace. At the refined crossing the changes are −35.71%
and +34.56%. The more peripheral FN distribution compensates its lower
central density in the surface integral.

## Observables and reproducibility

Nine ordinary inputs vary radius, field and work function around the
4 nm, 20 nm gap, 8 V/nm W_Li anchor and include strong and weak charge
examples. Together with the two crossing meshes this gives eleven
[voltage stencils](stencils.csv). Each uses four laws with both solvers
at five voltages, 220 pairs in total. Hold geometry, law and solver fixed.
With x = ln(V/V₀), central differences of I at x = ±0.0025 and ±0.005
give dI/dx. Divide by V₀ and combine as (4D_small − D_large)/3.
The largest relative difference between the two raw estimates was 0.169%.
The slopes describe fixed branches, excluding any discrete switching.

[Density profiles](density.csv) retain annular area, coordinates and
local density on cap and flank. [Diagnostics](diagnostics.csv) include
area-weighted absolute profile difference divided by reference current
and the total variation distance of normalized panel currents. At the
first crossing these are 31.56% and 15.78%. RMS radius weights the traced
cap rays by flux. Untraced flank current enters only the emitted total.
All CSV errors are fractions. The comparison shares the stationary
regularized beam, idealized barrier and finite-band ER model. The total
current tolerance gives no guarantee for any other observable.

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv09c
bash scripts/experiment.sh mv09c --campaign all --workers 4
```

The default rebuilds the [summary](summary.json), tables and plot from
archives under `build/mv09c/archive-report`. The full campaign needs a C
compiler and the usual Python environment. It writes under `build/mv09c`.
Use `--campaign sweep` or `--campaign automatic` to rerun either part.
[Tests](../../tests/test_mv09c.py) cover routing, budget composition,
synthetic cancellation, both root brackets, derivatives and profile integrals.
