# MV-08B.2 · Adaptive cap trajectories and fixed-voltage checks

## Problem and objective

[MV-08B.1](../mv08b/README.md) found 12 failures in 80 complete
three-level checks. All 12 concerned the RMS radius of the anode spot.
A group can carry the correct current but send it to the wrong radius.
We test the launch discretization against one trajectory per cap panel,
repeat the interrupted high-field jobs with their original controls and
locate the 5% Laplace current discrepancy at a prescribed vacuum voltage.

## Physical model and assumptions

The [EV-02 geometry](../../viz/ev02_field.py) and [MV-08B.1 parameters](../../viz/mv08b.py)
are unchanged. Use the Li-type W tip with radius 4 nm, height 1600 nm,
uniform representative work function 4.50 eV and gaps 5 and 80 nm. The
work function is a model input. No parameters were fitted in this study.
The labels 8 and 13 V/nm refer to the first ring in the original N=32
vacuum solution. Hold voltage fixed across meshes and between solvers.

Compare Laplace and stationary self-consistent Poisson for each of
elementary FN, planar MG, curved MG and energy-resolved (ER) WKB/Kemble.
Each Poisson branch re-evaluates its own charge, field, emission and
trajectories. The inherited free-electron supply, image approximation,
regularized ring fields and classical transport remain in force. Total
emission includes the small flank current. Only the cap supplies traced
trajectories and collected flux. There is no series voltage loss.

## Numerical experiment and implementation

The original algorithm assigns each contiguous group of panels to a
central ray. [AdaptivePair](../../viz/mv08b2.py) decorates the existing
CurvedPair. At each emission evaluation the integrated cap currents
$q_j=J_j A_j$ define a discrete measure on the normalized meridional
coordinate $x_j=(j+1/2)/N$ for zero-based panel index $j$. A projected
multiplication operator with reorthogonalization gives G Gaussian nodes
$t_g$ and current weights $w_g$. Check

$$
\sum_g w_g t_g^k = \sum_j q_j x_j^k,\qquad k=0,\ldots,2G-1.
$$

Interpolate the surface position and unit normal, apply the launch
offset and retrace the moving sources. The anode RMS radius is
$\sqrt{\sum_g w_g r_g^2/\sum_g w_g}$. Moment matching on the surface
does not guarantee accuracy after nonlinear transport. We therefore
also solve the N=32 ER cases with all 32 panel rays independently.

The [C evaluator](../../viz/native/mv08b2_ring.c) uses six arithmetic–
geometric mean updates for regular SIMD blocks and the original scalar
kernel near rings and the axis. It retains all source and image terms.
[Tests](../../tests/test_mv08b2.py) compare both kernels and check
moments, flux, RMS, voltage, parameter matching and threshold brackets.
The original solver and archives are unchanged.

## Results at nominal 8 V/nm

The prescribed biases are 20.58373294 and 48.79104730 V. Change one
control at a time around N=32 and G=6. Use N=24/32/48 at G=6 and
G=4/6/8 at N=32. The 40 paired runs give 160 checks across two gaps,
four laws, two solvers, two controls and five observables. Each check
requires both successive absolute relative changes to stay within
1% for first-ring field and 5% for all other observables.

All 160 [checks](transitions.csv) pass, including the 80 comparable
curved-MG and ER checks. The largest Poisson changes are 0.7374% for
emitted and collected currents, 0.1593% for field, 1.5150% for effective
area and 0.0437% for RMS. These are sensitivity screens.

| Gap (nm) | ER Poisson legacy G=6 RMS (nm) | Adaptive G=6 RMS (nm) | All 32 RMS (nm) | Adaptive vs all 32 current |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 6.121568 | 5.793451 | 5.793448 | +0.00441% |
| 80 | 73.584126 | 70.251614 | 70.253634 | +0.00520% |

![Mesh and launch count sensitivity of the ER anode spot](optics.png)

In 16 extra curved-MG and ER runs, launch offset 0.12/0.16/0.20 nm
and ring softening 0.08/0.12/0.16 nm vary separately. The largest
absolute Poisson changes from baseline for current and RMS are 0.0380%
and 0.0752% for offset, 0.0215% and 0.0064% for softening. These are
regularization checks. See [comparisons](comparisons.csv).

## Strong field at 80 nm

All four interrupted N=64 jobs resolved at 79.28545186 V (nominal
13 V/nm) with the original grouping, 12 groups, 16 residence nodes,
0.08 nm launch offset and 0.06 nm softening. We removed the earlier
180 s job limit for this campaign. The previous timeout rows remain
in [MV-08B.1](../mv08b/high/runs.csv).

| Law | Poisson current N=64 (µA) | Current change from N=32 | First-ring field change | RMS change |
| --- | ---: | ---: | ---: | ---: |
| FN | 18.981 | −0.130% | −0.045% | −2.895% |
| Planar MG | 626.935 | −2.886% | −1.141% | −1.967% |
| Curved MG | 444.758 | −0.204% | −1.233% | −2.436% |
| ER | 405.614 | −0.454% | −1.071% | −2.411% |

[Several controls change together](high-changes.csv). Three first-ring
fields exceed the 1% sensitivity criterion. The four resolved fixed
points alone cannot establish high-field convergence.

## Direct 5% current crossings

[Refine the roots](../../viz/mv08b2_crossings.py) of
$|I_{L,ER}(V)/I_{P,ER}(V)-1|-0.05$ with a fresh paired calculation
at each distinct voltage and nonlinear tolerance 0.00005. The initial
voltage bracket corresponds to nominal 7.5–9.5 V/nm. Verify opposite
signs at voltages 0.05% below and above each root. The [report](../../viz/mv08b2_report.py)
checks those ratios against [60 raw paired solves](threshold-extended/).

| Gap (nm) | N=32 G=6 (V) | N=32 G=8 (V) | N=48 G=6 (V) |
| ---: | ---: | ---: | ---: |
| 5 | 23.18534 | 23.17850 | 23.16926 |
| 80 | 49.20948 | 49.21029 | 49.18750 |

[All six brackets](threshold-extended/crossings.csv) are verified.
Refining either control moves the crossing by less than 0.07% here.
The displayed digits aid reproducibility. These are local crossings
for total ER current in this stationary model. The bracket width
does not measure physical uncertainty or guarantee global uniqueness.

## Reproduction

Run from the repository root with the MV-08B.1 Python dependencies
(NumPy, SciPy, Matplotlib). The default command rebuilds the report
from the archived CSVs in build/mv08b2/archive-report. A new simulation
also requires a C99 compiler supporting the supplied GCC SIMD flags.

```bash
python3 -m unittest discover -s tests -v
bash scripts/experiment.sh mv08b2
MV08B2_CAMPAIGN=all MV08B2_WORKERS=2 bash scripts/experiment.sh mv08b2
```

The last command recomputes 62 paired configurations and all six roots
under build/mv08b2. For individual runs select optics, controls,
all-rings, high, threshold (base roots only) or threshold-extended.
Completed non-threshold jobs can resume from matching checkpoints.
The archived high-field rows came from the legacy execution wrapper
using the accelerated kernel. Runtime and checkpoint metadata vary
across runs. No compiled binaries are required for archive reporting.

## Conclusion

Adaptive cap quadrature substantially reduces optical sensitivity for
these two gaps. Keep the original grouping for direct comparisons.
Independent high-field refinement, other materials and radii, planar
derivative coverage and independent Fortran validation remain open
in [the roadmap](../../ROADMAP.md). No automatic model selection is
enabled by these measurements.
