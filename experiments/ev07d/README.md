# EV-07D · Spatial work-function maps and patch fields

## Problem statement

[EV-07A–C](../ev07/README.md) used uniform work functions to isolate
material and contact-offset effects. It cannot distinguish two surfaces
with the same average work function but different placement of low-
and high-work-function regions. The work function also shifts the vacuum
level locally, so nonuniformity creates electrostatic patch fields.

## Objective

Preserve the three existing emission laws, the terminal voltage convention,
the EV-05, EV-06B and EV-06D references, and the distinction between
target-conditioned and forward currents. Determine whether the location
of a work-function variation matters independently of the mean, and whether
patch electrostatics reinforces or counteracts the local-barrier effect.

## Short theory

A connected metallic cathode shares a Fermi level, but its vacuum-side
work function can depend on position. See
[Forbes, Field electron emission theory](https://doi.org/10.1109/VMNEYR.2016.7880403),
the section on work function and patch fields, and
[Sadeghi (2013), section 2.1](https://edoc.unibas.ch/30257/1/Thesis_Sadeghi.pdf).

With work functions in eV and voltage drops in V, use their numerical
equivalence per elementary charge. Let $D=\phi_0-U_{\rm vac}$, where
$U_{\rm vac}$ is electron vacuum potential energy relative to the cathode
Fermi energy. Then

$$
D(s)=-(\phi(s)-\phi_0),\quad
D(\mathrm{anode})=V_{\rm app}-(\phi_{Au}-\phi_0)-RI.
$$

The cathode boundary perturbation is represented by the same axisymmetric
single-layer influence matrix $M$:

$$
M\sigma_{\rm patch}=\phi(s)-\phi_0,
\qquad
D_{\rm patch}(\mathbf x)=-K(\mathbf x)\sigma_{\rm patch}.
$$

The local outward extracting field is the vacuum-side derivative of
$D$, not simply the patch single-layer density. The barrier measured
from the local surface vacuum level is

$$
H_s(x)=\phi(s)-[D(\mathbf s+x\mathbf n)-D(\mathbf s)]
+U_{\rm image}(x).
$$

This avoids counting the local boundary offset twice. The original
planar MG uses the corrected local normal field; the curved MG and
energy-resolved laws integrate their existing image/barrier profiles
using the full local drop. All ring currents use the original
midpoint ring areas $2\pi r_i\Delta s_i$.

The EV-07 diagnostic uses $I_*=10$ nA to compute circuit voltage
and normalize the shape of the deposited emission. The required
common scale is $\eta=I_*/I_{\rm full}(I_*)$. This is an inverse
uniform coverage diagnostic, not a prediction of forward current
or the geometric area of a single spot. Here the effective emission
area is additionally reported as $I_{\rm full}/J_{\max}$.

## Experiment description

Representative endpoints are 4.44 eV (clean W(111)) and 5.44 eV
(clean W(110)); Derry, Kern & Worth,
[J. Vac. Sci. Technol. A 33, 060801 (2015)](https://doi.org/10.1116/1.4934685),
with values tabulated in [Table I of the later study](https://doi.org/10.1149/1945-7111/ae0553).
These are literature work functions of clean surfaces, not orientation
measurements for this tip.

For the synthetic maps use the **same cap-area-weighted mean 4.94 eV**.
The smooth shape in normalized cap angle $u\in[0,1]$ is
$g(u)=(1-u^2)^2[\cos(\pi u)-c]$, with $c$ set by the ring-area
weighted mean and normalization by $\max |g|$.
The two distributions are $\phi_{\pm}=4.94\pm0.50g/\max|g|$ eV.
The flank and rear disk retain 4.94 eV. This choice makes the
values join smoothly to the uniform flank and has zero pole slope.
It does not imply a realistic facet topology.

| Scenario | Apex work function | Patch electrostatic field |
|---|---:|---|
| baseline | 4.50 eV | no |
| uniform_mean | 4.94 eV | no |
| high_apex_local | 5.44 eV | no, ablation |
| low_apex_local | 4.44 eV | no, ablation |
| high_apex_patch | 5.44 eV | yes |
| low_apex_patch | 4.44 eV | yes |

All non-baseline cases use the same mean/reference contact voltage
$5.10-4.94=0.16$ V. The full base sweep is 8 gaps × 6 scenarios × 3
laws at the measured 10 nA crossing. The extreme gaps are additionally
checked on 96 rather than 64 cap panels for the two patch maps and
uniform-mean case, and separately for genuine no-fit forward currents
with the original frozen-path Poisson iteration.

## Implementation

- [ev07d.py](../../viz/ev07d.py): spatial profile construction, patch
  Dirichlet response, vacuum-side derivative, target-conditioned
  and forward evaluations, ring-level profiles.
- [ev06_tip.py](../../viz/ev06_tip.py): extract common ring currents
  from the previous local evaluator, support scalar or per-ring
  work function, preserve the original group aggregation API.
- [test_ev07d.py](../../test/test_ev07d.py): equal means, symmetry of
  patch response, uniform-law regression, current normalization,
  saved reference completeness.

Run from repository root:

```bash
EV07D_WORKERS=4 bash scripts/experiment.sh ev07d
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev07d.py \
    --gaps 5 80 --cases uniform_mean high_apex_patch low_apex_patch \
    --mesh 96 --output build/ev07d-mesh96
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev07d.py \
    --gaps 5 80 --cases uniform_mean high_apex_patch low_apex_patch \
    --forward --output build/ev07d-forward
```

## Assumptions and compromises

- Axisymmetric smooth maps are not atomic facets, adsorbates or a real
  surface map. Effective vacuum-side boundary conditions cannot resolve
  atomic dipoles or electron supply changes near patch boundaries.
- The previous image self-energy is unchanged. Normal-ray 1D WKB and
  planar MG retain their previous validity restrictions.
- The patch normal derivative is extrapolated from 0.04, 0.08 and
  0.12 nm. A second offset set (0.06, 0.12, 0.18 nm) is a sensitivity
  check, not a continuum proof.
- Use the EV-06B fixed ballistic paths and local launch-representative
  vacuum level for residence times. The patch field can bend trajectories
  in reality; the EV-06D uniform-material moving-path reference is retained
  but no patch-aware trajectory re-tracing is claimed.
- The inherited forward frozen-path domain guard compares against the
  uniform reference field; the output records the patch and target-
  conditioned charge contributions separately. A forward result is
  still limited to this transport approximation.
- The inverse diagnostic does not identify a physical active spot or
  fit an unknown work-function map. No experimental data beyond the
  established crossings are introduced.

## Results

All 144 base combinations resolved. The maximum measured-current
space-charge apex deficit relative to the patch-corrected empty-gap
field is 8.38e-6 (0.000838%). The maximum absolute patch normal-field
change between the two derivative offset sets is 0.000858 V/nm.
The 18 matched mesh checks resolved with maximum absolute current
change 0.168% and maximum apex-field change 0.0165%.

| Map | Planar MG median $I_{full}/I_*$ | Curved MG | Energy-resolved |
|---|---:|---:|---:|
| Uniform 4.50 eV | 15,927 | 5,417 | 4,773 |
| Uniform 4.94 eV | 4,905 | 1,335 | 1,198 |
| High apex, local only | 3,405 | 789 | 712 |
| Low apex, local only | 9,285 | 3,189 | 2,807 |
| High apex, patch field | 3,555 | 846 | 763 |
| Low apex, patch field | 7,920 | 2,598 | 2,301 |

For the energy-resolved law the median effective area changes from
65.90 nm² (high-phi apex, patch field) to 18.13 nm² (low-phi apex,
patch field). The median fraction of total current from the first
quarter of the cap in meridional angle changes from 24.7% to 60.4%.
At 5 nm the high-phi apex patch contributes +0.375 V/nm to the
extracting field, while the opposite map contributes −0.375 V/nm.
This partially compensates the work-function contrast, rather
than eliminating it.

![Work function, normal field and normalized emission profiles](profiles.png)

All 18 forward cases at extreme gaps resolve under the original
fixed-path domain guard. For the energy-resolved law:

| Gap | Uniform mean | High-phi apex + patch | Low-phi apex + patch |
|---|---:|---:|---:|
| 5 nm | 18.78 µA | 10.26 µA | 37.12 µA |
| 80 nm | 8.69 µA | 5.82 µA | 15.73 µA |

The measured crossing is 10 nA (0.01 µA), not these forward currents.

- [Base scalar data](conditioned.csv) · [Summary](summary.csv)
- [Ring profiles, gzip CSV](rings.csv.gz) (decompress with gzip -dc).
- [96-panel checks](mesh96.csv) · [No-fit forward cases](forward.csv)

## Conclusion

The position of the work-function variation matters despite exactly equal
mean values. For these illustrative maps patch fields counteract part
of the barrier-only contrast, but the residual current differs by roughly
a factor of three between the two coupled profiles. Neither map alone
reproduces the measured current. Next isolate patch size and contrast,
trace the emitted beam in the actual patch field, and compare with
independently characterized emitter surfaces.
