# MV-09E · One model pair per voltage interval

## Question

[MV-09D](../mv09d/README.md) found a spurious negative slope when a voltage
sweep changed branches. Can we retain an inexpensive model for a complete
sampled interval while checking current, differential conductance and anode
spot size separately?

## Design

The [six series](../../viz/mv09e_sweep.py) include two transition studies
and four new geometries. H/R = 400, with uniform work functions inherited
from [MV-09D](../../viz/mv09d_design.py). W_Li is the EV-03 reference
assumption. The studies change neither the material database nor any
production eligibility list.

| Series | Radius (nm) | Gap (nm) | Nominal center field (V/nm) | Log step h | Current limit |
|---|---:|---:|---:|---:|---:|
| W_edge | 4.10 | 24 | 8.315 | 0.0025 | 5% |
| Pt_edge | 4.25 | 22 | 9.355 | 0.0025 | 10% |
| Mo | 3.65 | 33 | 8.48 | 0.01 | 5% |
| Cu | 5.15 | 27 | 7.54 | 0.01 | 15% |
| Ni | 4.35 | 19 | 7.86 | 0.01 | 10% |
| W_Li | 5.45 | 35 | 8.55 | 0.01 | 15% |

The empty-gap first-ring field on N = 32 determines V₀. Both meshes use
Vⱼ = V₀ exp(jh) at nine points from j = −4 through +4. The five centers
−2 through +2 define the reported interval. The four outer points support
differentiation only. The policy locks the pair for all nine evaluations.
The [pointwise baseline](automatic.csv) is the MV-09D trial version of
MV-09C with its original current rules. It is intentionally allowed to
try shortcuts on these inputs. The guarded MV-09C remains unchanged.

[216 paired solves](stencils.csv) cover two emission laws, two resolutions
(32 panels / 6 groups and 48 / 8) and 54 voltages. Both laws have their
own Laplace and self-consistent Poisson solutions. The reference is
energy-resolved emission (ER) with Poisson. Charge and current closure
use a 2×10⁻⁵ tolerance in the stencils. The live calls use the inherited
2×10⁻⁴ setting. FN and planar Murphy–Good are still available in MV-09C.

## Offline qualification

[Selection](../../viz/mv09e_policy.py) uses the total emitted current I,
differential conductance G and flux-weighted RMS impact radius of the
traced cap. At each center let D(h) = (Iⱼ₊₁ − Iⱼ₋₁)/(2 h Vⱼ).
On smooth fixed branches G = (4 D(h) − D(2h))/3. The defaults for G and
RMS are 5% and 2% respectively, as in MV-09D.

For each observable X and candidate law m with solver S, calculate

$$
a=|X_{m,P}/X_{ER,P}-1|,\qquad b=|X_{m,S}/X_{m,P}-1|.
$$

Here P denotes Poisson. The [screen](scores.csv) uses the larger of
a + b + ab on the two meshes. This prevents opposite errors from buying
additional tolerance. Add the larger observed relative mesh shift of
the candidate and the reference. For G also add their largest observed
|D(h) − D(2h)| / G across both meshes. These reserves are empirical
sensitivity indicators. The reference has zero approximation cost and
still has to pass the numerical checks.

1. Screen the endpoints and midpoint. Prefer curved MG + Laplace, then
   ER + Laplace, curved MG + Poisson, finally ER + Poisson. This is a
   fixed priority based on avoiding closure and energy integration.
2. Check both remaining centers. If any criterion fails, use ER + Poisson
   throughout. The verification centers share differentiation data with
   the pilot centers, so they are not independent samples.
3. Return `unresolved_reference` with no selected pair if the reference
   reserve exceeds a budget. A missing or inconsistent archive aborts
   the [audit](../../viz/mv09e_report.py).

[Curves](curves.csv) use the same centered D(h) for both policies on
tightened currents and compare with fixed-branch reference G. No
extrapolation is used on a mixed branch. The current-only [live replay](replay.csv)
reruns the selected pair at every voltage and checks the currents against
the corresponding forced branch.

## Results

![Differential conductance with pointwise and interval policies](intervals.png)

| Series | Fixed pair | Max pointwise G error | Max interval G error | Max interval I error | Max interval RMS error |
|---|---|---:|---:|---:|---:|
| W_edge | ER + Poisson | 77.014% | 0.010% | 0 | 0 |
| Pt_edge | ER + Laplace | 116.633% | 0.774% | 0.419% | 0.066% |
| Mo | ER + Poisson | 17.206% | 0.173% | 0 | 0 |
| Cu | ER + Poisson | 15.226% | 0.221% | 0 | 0 |
| Ni | ER + Laplace | 10.016% | 0.981% | 0.375% | 0.061% |
| W_Li | ER + Poisson | 10.289% | 0.105% | 0 | 0 |

For Pt at the center, switching gives −45.02 nA/V, while ER + Laplace
gives +278.82 nA/V and the reference gives +276.79 nA/V. Both negative
slopes disappeared. At Cu the pointwise selector already uses a single
branch. Its slope error still exceeds 15%. Freezing a branch eliminates
a jump, while checking the slope addresses the separate approximation error.

Zero current and RMS errors mean the selector retained the same numerical
reference. Residual slope differences on those branches measure the finite
difference effect. These data cover five centers per series. They do not
guarantee accuracy between samples or validate the underlying physics
against an independent solver.

## Cost and reproduction

[Interval timings](intervals.csv) separate the sum of model setup and
paired calls for the two-mesh qualification from the two current-only
runs. Both current-only runs construct a fresh model at each of the nine
voltages. Pt took 26.89 s pointwise and 14.87 s on fixed replay, after
135.78 s of qualification. Ni took 28.17 s and 14.93 s after 123.82 s.
Cu took 19.56 s and 40.35 s because the interval required Poisson.
The qualification column excludes analysis, field calibration and file
I/O. These are descriptive per-series elapsed times from six concurrent
workers. They cannot establish a general speedup. The full qualification
already computes the reference values on this grid.

From the project root run the following commands as needed.

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv09e
bash scripts/experiment.sh mv09e --current 0.05 --conductance 0.03 --rms 0.01
bash scripts/experiment.sh mv09e --campaign replay --workers 6
bash scripts/experiment.sh mv09e --campaign all --workers 6
```

The default audits the archives, reconstructs the [summary](summary.json)
and writes to `build/mv09e/archive-report`. Custom relative budgets only
change the interval policy. The pointwise baseline keeps its original
limits. Custom archive reports omit fixed replay timings. Use `replay`
to re-evaluate the selected pair under `build/mv09e/live-replay`, or
`all` to recalculate every branch under `build/mv09e`. Both live modes
need a C compiler and the project Python environment. The
[tests](../../tests/test_mv09e.py) include cancellation, fallback, missing
records, numerical sensitivity and sign checks.
