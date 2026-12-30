# MV-08B.3 · Which controls change the high-field solution?

## Problem and objective

[MV-08B.2](../mv08b2/README.md) completed four high-field repeats.
Three Poisson first-ring fields changed by more than 1% even though the
emitted currents changed by less than 3%. Eight parameters changed
together. This study separates them and compares the two launch rules
at **identical vacuum voltage and numerical controls**.

## Physics and observables

Use the [EV-02 tip](../ev02/README.md) with the inherited
[geometry](../../viz/ev02_field.py) and [uniform W input](../../viz/ev03_reference.py).
The apex radius is 4 nm, the height is 1600 nm and the work function is
4.50 eV. These are representative inputs for the Li-type pilot. No
material parameters have been fitted or changed. The 80 nm gap has a
prescribed 79.28545186 V vacuum bias throughout. The nominal 13 V/nm
label is the N=32 empty-gap first-ring field. It is not imposed on the
other meshes or on the charged solution.

Each elementary FN, planar MG, curved MG and energy-resolved (ER)
WKB/Kemble calculation has a Laplace comparator and its own stationary
moving-charge Poisson solution. The [B.1 barrier model](../mv08b/README.md)
and [transport and energy guards](../../viz/ev06d_transport.py) are
unchanged. The source rule selects either one central trajectory per
contiguous group or the [B.2 Gaussian rule](../../viz/mv08b2.py)
updated with the cap current in each iteration. Both deposit charge
using Gauss–Legendre residence times along their current trajectories.

Total emitted current includes the small flank contribution. Only
the cap current is transported. With trajectory currents $w_g$ and
anode radii $r_g$, check $I_{col}=\sum_g w_g$ and
$R_{rms}=\sqrt{\sum_g w_g r_g^2/I_{col}}$ against the stored profiles.
The effective area $A_{eff}=I/J_1$ is a derived quantity. A change in
local density $J_1$ can substantially change this area even if the
surface integral $I$ remains stable. Reconstructing $J_1$ from the
area is an identity, not an independent measurement.

The center of panel 1 moves with the mesh. The field table also samples
the Poisson profile at a common normalized meridional arc $x=1/32$
by linear interpolation between panel centers $x_j=(j+1/2)/N$.
This point lies inside the sampled arc on all meshes. Neither field
is an extrapolated pole value.

## Experimental design

[Campaign definitions](../../viz/mv08b3.py) produce 72 new paired
calculations. Combine them with the four [B.1 base](../mv08b/high/runs.csv)
and four [B.2 fine](../mv08b2/high/runs.csv) archived pairs. The four
old timeout records remain in their original archive.

| Control | Baseline | Independent alternatives | Combined repeat |
| --- | ---: | ---: | ---: |
| Cap panels N | 32 | 24, 64 | 64 |
| Cap trajectories G | 6 | 4, 8, 12 | 12 |
| Residence nodes per trajectory | 12 | 8, 16 | 16 |
| Launch offset (nm) | 0.16 | 0.08, 0.20 | 0.08 |
| Ring softening (nm) | 0.12 | 0.06, 0.16 | 0.06 |
| DOP853 relative tolerance | 1e-7 | 5e-8 | 5e-8 |
| Maximum scaled time step | 0.12 | 0.08 | 0.08 |
| Nonlinear tolerance | 2e-4 | 1e-4 | 1e-4 |

The adaptive runs comprise 44 [baseline and sweep cases](independent/runs.csv)
and 20 [extensions](extended/runs.csv). Eight [legacy repeats](legacy/runs.csv)
isolate N=64 and G=12 separately at the base settings. The legacy and
adaptive branches therefore overlap at four configurations per law.
Barrier profile, action and energy quadrature orders stay at 129, 64
and 32. The launch offset and softening change the regularized model.
They are sensitivity checks, not pure discretization refinements.

## Reading the results

The [report generator](../../viz/mv08b3_report.py) checks run identity,
source method, geometry, material, voltage, controls, cap flux, field
and RMS. It preserves missing solver values. In [changes.csv](changes.csv)
each signed difference is candidate/reference minus one. For each
source rule use its own base. Rows named method_at_* compare adaptive
to legacy at identical controls. The 12-ray repeat directly compares
6 to 12 rays in this file.

The [200 screens](screens.csv) cover 4 laws × 2 solvers × 5 controls ×
5 observables. Each compares successive levels in **increasing numerical
order**. For G these are 4, 6, 8 and 12. Both 6→8 and 8→12 therefore
count even when 6→12 is small. A screen requires every absolute step
to be at most 1% for the first-ring field or 5% for emitted current,
collected current, effective area and spot RMS. A missing value prevents
a pass. Two-level solver checks and combined changes are reported
separately. These thresholds describe observed sensitivity only.

## Results

All 72 new pairs and 8 archived pairs resolved. Of 200 adaptive
screens, 198 met the specified limits. The two exceptions were the
first-ring field and effective area for Poisson with planar MG.

| G step | First-ring field change | Effective area change |
| --- | ---: | ---: |
| 4 → 6 | −1.310% | +9.732% |
| 6 → 8 | −0.436% | +3.162% |
| 8 → 12 | +0.317% | −2.246% |

The direction reverses at the last step. Comparing only the two
endpoints would hide this behavior. Four rays are insufficient for
these local observables under the chosen criteria.

![Poisson field and current changes under isolated and combined refinement](sensitivity.png)

The dashed lines show the ±1% field criterion. Mesh only changes
N from 32 to 64 at G=6. Rays only changes G from 6 to 12 at N=32.
Combined changes all eight controls. Each percentage uses the same
source rule in its numerator and denominator.

| Law | Legacy ΔF₁, mesh only | Adaptive ΔF₁, mesh only | Legacy ΔF₁, rays only | Adaptive ΔF₁, rays only |
| --- | ---: | ---: | ---: | ---: |
| FN | −0.038% | +0.019% | −0.074% | +0.001% |
| Planar MG | −1.555% | +0.317% | −2.456% | −0.120% |
| Curved MG | −1.189% | +0.201% | −1.805% | −0.013% |
| ER | −1.059% | +0.183% | −1.619% | −0.010% |

With legacy grouping, changing N also moves the selected representative
panels. At the common arc position, the largest absolute mesh-only field
change was 1.826% with legacy launch and 0.109% with adaptive launch.
The comparison therefore remains sensitive to how charge is represented
even when the observation point is fixed.

| Adaptive combined case | Poisson current (µA) | F₁ (V/nm) | ΔI | ΔF₁ | Spot RMS (nm) |
| --- | ---: | ---: | ---: | ---: | ---: |
| FN | 18.979 | 12.9246 | −0.121% | −0.030% | 90.185 |
| Planar MG | 626.157 | 10.6722 | −2.609% | −0.809% | 106.224 |
| Curved MG | 444.155 | 11.2538 | −0.045% | −0.917% | 96.505 |
| ER | 405.127 | 11.4183 | −0.302% | −0.782% | 96.596 |

For planar MG, changing only the launch offset from 0.16 to 0.08 nm
reduced the adaptive Poisson current by 2.400%. Changing only the
mesh increased it by 0.028%. Tightening the ODE tolerance, maximum step
or nonlinear tolerance separately changed the five scored Poisson
observables by less than 0.00012%. Effects need not add in the coupled
problem.

## Conclusion and limits

Adaptive launch reduced the observed dependence of the first-ring
field on N and G. All four adaptive combined field changes are below
1%, but this does not establish an absolute error bound. At the same
combined settings, switching from legacy to adaptive launch changes
the planar MG effective area by +9.984% and its first-ring field by
−1.335%. Retain both methods and report the chosen launch convention.
No automatic model selection follows from these data. Independent
reference validation and other materials and geometries remain open
in the [roadmap](../../ROADMAP.md).

## Reproduction

From the repository root, use the existing Python environment or run
`bash scripts/experiment.sh setup` once. The test command selects the
same interpreter as the experiment. The default report reconstructs
the tables and figure under `build/mv08b3/archive-report` from CSV files.

```bash
bash scripts/experiment.sh test-python
bash scripts/experiment.sh mv08b3
```

For a fresh run of all 72 pairs with the B.2 native C kernel, use a
C99 compiler supporting its GCC SIMD flags. The run writes only to
`build/mv08b3` and reads the eight earlier pairs from their archives.

```bash
MV08B3_CAMPAIGN=all MV08B3_WORKERS=2 bash scripts/experiment.sh mv08b3
```

Individual campaigns are `independent`, `extended` and `legacy`.
Completed checkpoints with matching method, run ID and source revision
are reusable. Revision hashes cover reporting code as well as solvers
and may differ between batches. See the [regression tests](../../tests/test_mv08b3.py).
