# MV-09B · Choosing the emission law at a fixed vacuum solver

## Question

When can a simpler emission law approximate the integrated energy-resolved
(ER) current? [MV-09A](../mv09a/README.md) selected the vacuum solver.
Here the user fixes either Laplace or Poisson for every candidate. All
earlier commands and data remain available.

## Practical use

```bash
bash scripts/experiment.sh mv09b --campaign run --solver poisson --law auto \
    --radius-nm 4.5 --gap-nm 25 --metal Pt --field-v-nm 8.3 --tolerance 0.10
bash scripts/experiment.sh mv09b --solver laplace --law curved_mg
bash scripts/experiment.sh mv09b --solver poisson --law energy_resolved
```

The [selector](../../viz/mv09b.py) defaults to a 5% current tolerance,
Poisson and automatic emission selection. Forced laws are `fn`,
`planar_mg`, `curved_mg` and `energy_resolved`. Specify the tolerance as
a fraction. The output includes the requested and selected law, decision
reason, optional estimate, elapsed seconds, total emitted current in nA
and Poisson diagnostics where applicable. Unsupported or unconverged
calculations return no current and a nonzero CLI exit status.

## Matched reference

For a fixed solver S the signed relative error is

$$
e_{m,S}=I_{m,S}/I_{ER,S}-1.
$$

The reference uses the same radius, gap, material, voltage and discretisation
as the candidate. A Poisson calculation closes its own charge, trajectories
and surface current for each law. The empty-gap first-ring field fixes the
voltage once per geometry and bias. The total includes the small flank
contribution, while only cap currents feed the beam.

The [B.6 experiment](../mv08b6/README.md) supplies the four matched laws for
29 inputs. H/R = 400, with 32 cap panels, 6 adaptive flux groups and
12 residence nodes per ray. Uniform work functions come from
[MV-06](../../viz/mv06_planar.py). W_Li is the separate EV-03 assumption
of 4.50 eV. W, Mo and Pt use [the existing material values](../../src/materials.f90)
of 4.55, 4.60 and 5.65 eV, respectively.

The [ER calculation](../../viz/ev04c_supply.py) integrates nonlinear
energy-dependent WKB action with Kemble transmission over an assumed
10 eV supply band. This comparison shares the idealized barrier, supply
and transport assumptions with earlier work. Agreement with ER alone
cannot validate a real emitter.

## Archived comparison

[Signed errors and currents](archive_comparison.csv) give the following
ranges over 29 conditions per solver. Positive values mean overprediction.

| Law | Laplace error | Poisson error |
|---|---:|---:|
| Fowler–Nordheim | −98.18% to −22.45% | −97.98% to −22.45% |
| Planar Murphy–Good | +143.23% to +10,316.65% | +109.70% to +10,307.54% |
| Curved Murphy–Good | +7.17% to +13.28% | +7.17% to +12.40% |

No simpler law meets 5% anywhere in this set. FN and planar MG also miss
15% on every point. Both remain available for explicit comparisons.
Automatic selection here is restricted to curved MG and ER.

## First-ring decision

The [probe](../../viz/mv09b_probe.py) uses one normal on the uncharged
surface, with the BEM potential and sphere-plane image energy. The fourth
supply ratio compares finite-band ER density to tangent curved MG density.
Inverting this ratio yields the estimate

$$
\widehat e = J_{\mathrm{curved\ MG},1}^{L}/J_{\mathrm{ER},1}^{L}-1.
$$

This costs one local supply integration on an already prepared geometry.
It needs neither the surface integral of ER nor a closed Poisson beam.
At a given shape, bias and material the estimate is identical for both
solvers. The actual error may differ because the charges and fields differ.

- At tolerances up to 5%, use ER directly and skip the probe.
- Otherwise select curved MG when the estimate is finite, nonnegative
  and the estimate plus 0.002 fits the requested budget capped at 0.15.
  The empirical 0.2 percentage point reserve provides no guaranteed bound.
- A failed probe, an estimate outside the budget, or an unlisted in-domain
  point selects ER. A failed automatic curved MG calculation triggers a
  fresh ER attempt at the same solver. An explicit forced law never changes.

The input box follows MV-09A (R = 3–6 nm, gap = 10–40 nm, nominal field
7–9 V/nm, up to 12 V/nm for Pt). Only the exact B.6 inputs and the three
additional cases below are eligible for a shortcut. [New probes](probes.csv)
are computed from the design without loading the archived currents. The
archive informed the choice of candidate laws and the strict cutoff, so
[archive decisions](archive_choices.csv) are an internal check.

| Budget | Curved MG chosen, Laplace | Curved MG chosen, Poisson | Unnecessary ER, Laplace / Poisson |
|---|---:|---:|---:|
| 5% | 0/29 | 0/29 | 0 / 0 |
| 10% | 8/29 | 8/29 | 1 / 6 |
| 15% | 29/29 | 29/29 | 0 / 0 |

## New comparisons

The [live series](live_comparison.csv) includes one overlapping check
(W_Li at R = 4 nm, gap 20 nm and 8 V/nm) and three predeclared inputs
absent from B.6. Curved MG errors are shown below.

| Material | R / gap (nm) | F (V/nm) | Estimate | Laplace | Poisson |
|---|---|---:|---:|---:|---:|
| W_Li, anchor | 4 / 20 | 8 | 11.82% | 11.19% | 10.71% |
| Pt | 4.5 / 25 | 8.3 | 8.90% | 8.61% | 8.60% |
| Mo | 5.25 / 25 | 8.3 | 11.36% | 10.66% | 9.96% |
| W_Li | 5 / 18 | 7.1 | 10.15% | 9.70% | 9.53% |

At 10% the selector accepts Pt on both solvers. It misses one eligible
Mo calculation and both new W_Li calculations. No false acceptance
occurred in the [live decisions](live_choices.csv) or archive comparison.
The first-ring estimate exceeded the observed curved MG error in all
these cases. There is no proof it will remain conservative elsewhere.
[Accuracy counts](accuracy.csv) keep live and archived results separate.

## Runtime

The [serial benchmark](../../viz/mv09b_benchmark.py) records [96 calls](runs.csv).
Each of four inputs has seven Laplace calls and 17 Poisson calls. All four
forced laws and three automatic budgets run once per solver. Poisson ER,
curved MG and the three automatic budgets run twice more in rotated order.
The [report](../../viz/mv09b_report.py) checks all automatic currents against
the corresponding forced law. It checks all eight anchor branches against
B.6. A failed or missing run prevents publication of a complete benchmark.

![First-ring screening and Poisson timing ratios](selection.png)

Each case contributes the median of three full Poisson runs. The totals
include constructing a fresh model, choosing the law and closing the
charged beam. Imports, compilation, one warm-up, separate archive probes
and writing reports are excluded. [Timings](timing.csv) include the
observed automatic ranges per case. The hardware and runtime environment
affect the results. See [software versions](environment.json).

| Budget | Forced ER total (s) | Automatic total (s) | Time saved |
|---|---:|---:|---:|
| 5% | 13.023 | 13.029 | −0.05% |
| 10% | 13.023 | 12.816 | 1.59% |
| 15% | 13.023 | 11.006 | 15.48% |

At 5% both routes execute ER. Differences of this size are timing noise.
At 10% only one input takes the shortcut, so the small observed gain needs
more measurements before extrapolation. At 15% curved MG runs on all four
inputs. The rule screens for current accuracy and does not guarantee
minimum wall time for every point. Combining law and vacuum solver errors
is reserved for MV-09C.

## Reproduction

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv09b
bash scripts/experiment.sh mv09b --campaign benchmark
```

The default verifies the archived data and rebuilds the figure and tables
under `build/mv09b/archive-report`. The benchmark creates new probes and
runs under `build/mv09b`. Use the usual C compiler and Python environment
(`bash scripts/experiment.sh setup` if needed). The [tests](../../tests/test_mv09b.py)
check live sampling, solver isolation, fallback, input identity, accuracy
and the repeated timing design. All CSV errors are dimensionless fractions.
