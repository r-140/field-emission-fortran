# EV-07F · Three-dimensional work-function maps

## Problem definition

In EV-07D/E a patch displaced from the pole necessarily covers an annulus.
A real crystalline facet, adsorbate, grain or defect is localized in azimuth
as well. Does breaking axial symmetry matter for current or electron optics
even if the total work-function contrast stays fixed?

## Goal

Solve the non-axisymmetric Laplace boundary-value problem on the EV-02
sphere-on-cone cathode, keep the previous emission laws and geometry, and
recover EV-07E's axisymmetric zero-beam limit. Compare matched-area patches,
the local-barrier-only ablation, additive electrostatics versus nonlinear
emission, and 3D anode impact distributions. Keep the beam-charged axisymmetric
reference separate. The full **3D beam Poisson** problem is a subsequent step;
there is no claim of a self-consistent 3D space-charge calculation here.

## Short theory

With a common metal Fermi reference, let D be the numerical vacuum potential
drop measured in V, D(s) = φ_ref − φ(s) and D(anode) = V_vac.
Resolve φ(s) in meridional arc length and azimuth α. Expand the patch boundary
and single-layer density in Fourier modes exp(i m α).

The single-layer matrix for mode m is the contour integral of the azimuthal
Fourier coefficient of the Coulomb kernel, minus the opposite anode image.
For a source ring of radius s, query radius r and vertical separation dz,

A = r² + s² + dz², B = 2 r s,
L = (sqrt(A+B) + sqrt(A−B))/2, q = r s/L².

The angular mean of cos(m α)/sqrt(A−B cos α) equals

q^m (1/2)_m / m! × 2F1(1/2, m+1/2; m+1; q²) / L.

Multiplication by s/2 supplies the single-layer kernel normalization. For m=0
this is the original elliptic-integral kernel. For q near one, evaluate K/E and
use the short stable recurrence; otherwise use the convergent hypergeometric
representation. Subtract the same logarithmic self-panel singularity in all
modes; solve each dense matrix independently. Reconstruct the vacuum drop as
V_vac minus the uniform and patch layer potentials, using the true vacuum-side
normal derivative for emission.

The relative drop for the normal barrier is D(x)−D(s). The tangential surface
field in the azimuthal direction is (1/r) ∂D/∂α. Integrate the same three laws
over the cap and flank with a uniform azimuth quadrature; the area of each
sector is its meridional ring area divided by the number of azimuth samples.

For classical 3D trajectories, dv/dt = (e/m_e) grad D and
K/e = D(x)−D(s_launch). Use an initial normal velocity at 0.16 nm offset,
then integrate to the first plane hit. The voltage is iterated with
EV-05 contact potential and bulk shank resistance; it is not fitted to 10 nA.

## Experiment description

- Geometry inherited from EV-02: cap radius 4 nm, 135° meridional angle.
  Gaps 5 and 80 nm at the measured 10 nA crossing terminal biases.
- Inherited representative clean-W work-function bounds 4.44 and 5.44 eV
  and equal cap mean 4.94 eV ([EV-07D](../ev07d/README.md), Derry et al.,
  [2015](https://doi.org/10.1116/1.4934685)). Not measured tip chemistry.
- Uniform, ring (EV-07E equal30), single and opposite pair maps. The latter
  two use a tapered reflected Gaussian in arc length, multiplied by
  (1 + sin(theta) cos(alpha))³ and
  (1 + sin²(theta) cos(2 alpha))³ respectively. These factors are polynomials
  of sphere coordinates and regular at the pole. Only modes 0..6 occur.
- Compensate the cap-area weighted mean, normalize the peak depression to
  0.50 eV, then choose meridional widths giving the same A_phi =
  integral(max(0, φ_ref−φ)/0.50 eV dA) as the ring. This matches the contrast
  area but not shape, polar center of the maximum, or number of patches.
- Separate interaction control: half-amplitude single map and sum of that
  map with its 180° rotation. Electrostatic superposition is exact; compare
  I_sum with 2 I_half − I_uniform at the same terminal bias (including the
  small nonlinear circuit feedback). This control is not equal-peak/area.
- Each law: local-only barrier ablation vs physical patch electrostatics.
  Main grid 48 cap, 96 flank and 48 back panels, 24 azimuths. Repeat at 64
  meridional panels with azimuth fixed and 48 azimuths with mesh fixed.
  Re-match discrete depression area each time: these are pairwise sensitivity
  checks of the discretized comparison, not fixed-profile Richardson studies.
- 3D impact controls for all four equal-area cases (energy-resolved law):
  6 meridional by 8 angular representatives. Compute both actual and empty
  uniform-reference paths at the same vacuum voltage and weights. Group
  azimuth ties share flux equally. The symmetry-reduced optional accelerator
  preserves the same field and paths; the original direct all-sector Python
  result is a separate reference. For axisymmetric Poisson comparison repeat
  EV-07E equal30 with all three laws at n=64.

![Cap work-function maps in arc-length/azimuth coordinates](maps.png)

## Implementation

- [Fourier BEM, emission and trajectories](../../viz/ev07f.py)
- [Optional native modal evaluator](../../viz/ev07f_native.py) and
  [C implementation](../../viz/native/fourier_field.c). Uses the same
  coefficients, Gauss nodes, opposite image and centered differences; only
  improves throughput. Python/SciPy remains the default.
- [EV-07E axisymmetric controls](../../viz/ev07e.py)
- [Tests](../../test/test_ev07f.py): exact modal kernel via independent angular
  quadrature, equal-area maps, rotation, superposition, native agreement,
  axisymmetric limit, archived runs and transport energy checks.

```bash
bash scripts/experiment.sh setup
EV07F_WORKERS=2 bash scripts/experiment.sh ev07f
export OPENBLAS_NUM_THREADS=1
.venv/bin/python viz/ev07f.py --mesh 64 --azimuth 24 --cases uniform ring single pair --axis-check --output build/ev07f-mesh64
.venv/bin/python viz/ev07f.py --mesh 48 --azimuth 48 --cases uniform ring single pair --laws energy_resolved --angular-groups 16 --output build/ev07f-az48
.venv/bin/python viz/ev07f.py --cases uniform ring single pair --laws energy_resolved --paths --groups 6 --angular-groups 8 --native --output build/ev07f-paths
.venv/bin/python viz/ev07e.py --mode transport --cases equal30 --native --workers 2 --output build/ev07f-axis-poisson
OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s test -p 'test_ev07f.py' -v
```

Omit --native to use the original Python kernel (substantially slower).
The optional C evaluator requires a C compiler, as in EV-06D.

## Assumptions and compromises

- The geometry remains axisymmetric. Only surface work function and the vacuum
  field are fully 3D; actual 3D surface morphology is not reconstructed.
- These are synthetic, smooth continuum maps. The matched ring's width
  parameter (~0.61 nm) approaches atomic scales. Actual facet maps, dipoles,
  tip contamination and microscopic tunneling require independent validation.
- Tunneling is along the local outward normal, with EV-04's spherical/anode
  image approximation. It does not solve a full 3D quantum scattering problem.
  All three laws preserve the EV-04C validity limits.
- The 3D trajectories are collisionless, stationary vacuum Laplace trajectories.
  No non-axisymmetric beam charge, thermal launch spread, electron self-image
  force in transport, or quantum exit distribution is included. Only cap flux
  is traced; the flank contribution is reported separately.
- Grouped impact points are flux-weighted representatives, not a measured
  continuous current-density image. Small centroid/footprint changes warrant
  independent group and launch refinement.
- Matching area by solving for width changes radial shape. The comparison is
  not a pure rotation/translation of fixed-size defects.

## Results

All 66 main cases, 42 meridional refinement cases and 14 azimuthal refinement
cases returned ok. The old EV-07E solver with zero beam on the same mesh and
vacuum bias agrees to a maximum relative difference of 2.99e-7 (planar and
both curved models).

![Forward current with and without patch field](currents.png)

Energy-resolved forward current in µA (no beam charge):

| Map | 5 nm local only | 5 nm patch | 80 nm local only | 80 nm patch |
|---|---:|---:|---:|---:|
| Uniform | 19.707 | 19.707 | 9.052 | 9.052 |
| Ring | 24.981 | 21.245 | 12.741 | 10.173 |
| Single | 23.045 | 21.519 | 11.607 | 10.407 |
| Pair | 22.928 | 21.273 | 11.637 | 10.304 |

The maximum azimuthal field is 0 for uniform/ring, 0.143 V/nm for a single
patch and 0.252 V/nm for the pair. Although the pair has zero first azimuthal
moment by half-turn symmetry, its field is not axisymmetric. The single map's
current-weighted absolute first harmonic is 0.192 (5 nm), 0.227 (80 nm).

At 48 cap panels, matching A_phi ≈ 9.865 nm² gives width parameters 0.614,
2.378 and 2.067 nm for ring, single and pair. Relative to the ring, the single
gives 1.29% and 2.30% more current at the two gaps; the pair gives 0.129%
and 1.29% more. The small pair/ring difference at 5 nm is below the maximum
observed meridional sensitivity.

### Nonlinear superposition control

| Gap (nm) | 2 I_half − I_uniform (µA) | I_sum (µA) | Relative difference |
|---:|---:|---:|---:|
| 5 | 20.790 | 20.515 | −1.325% |
| 80 | 9.963 | 9.785 | −1.785% |

This is a non-additive emission response to linearly superposed work-function
maps and fields at fixed terminal voltage, not evidence for a microscopic
interaction between defects. The voltage circuit is included.

### Numerical sensitivity and space charge

- Maximum relative change (all rows): 0.4695% for 48 to 64 cap panels.
- Maximum relative change (energy-resolved): 0.00822% for 24 to 48 azimuth
  samples. Both changes use discrete area re-matching as stated above.
- Compare n=64 equal30 ring at the same terminal bias with EV-07E
  self-consistent moving Poisson. Energy-resolved forward current changes
  from 21.284 to 20.225 µA at 5 nm and 10.185 to 9.710 µA at 80 nm.
  The planar MG change can reach 13.72%. These effects exceed the single/ring
  differences, so the 3D vacuum ranking is not a validated Poisson ranking.

### 3D ballistic transport

![Flux-weighted representative anode impact points](impacts.png)

All eight direct Python path cases returned ok. The values below come from
equal-area maps and use the energy-resolved emission fluxes at their
respective circuit voltages. These are grouped vacuum trajectories.

| Gap (nm) | Map | Centroid displacement (nm) | Patch-only RMS displacement (nm) | Footprint axis ratio |
|---:|---|---:|---:|---:|
| 5 | Uniform | 0 | 0 | 1.000 |
| 5 | Ring | 0 | 0.0718 | 1.000 |
| 5 | Single | 1.404 | 0.0691 | 1.053 |
| 5 | Pair | 0 | 0.0756 | 1.199 |
| 80 | Uniform | 0 | 0 | 1.000 |
| 80 | Ring | 0 | 0.7882 | 1.000 |
| 80 | Single | 14.632 | 0.7888 | 1.040 |
| 80 | Pair | 0 | 0.8439 | 1.176 |

Axis ratio is the square root of the ratio of major/minor covariance
eigenvalues, *not* the shape of an intensity contour. The centroid for the
single map at 80 nm is mostly from asymmetric emission weighting:
using the same flux over the original uniform-field paths gives 14.580 nm,
while re-tracing in the patch field moves the centroid by another 0.0527 nm.
Thus small path shifts do not imply a small shift of the flux-weighted
footprint. The pair has zero centroid by half-turn symmetry but is anisotropic.

At fixed 48 × 24 emission grid and eight angular representatives,
increase meridional groups from 6 to 12 in the 80 nm single case:

| Quantity | 6 groups | 12 groups |
|---|---:|---:|
| Centroid (nm) | 14.632 | 14.535 |
| Patch centroid shift (nm) | 0.05270 | 0.05613 |
| Patch RMS shift (nm) | 0.78883 | 0.69376 |
| Footprint axis ratio | 1.04044 | 1.03933 |

The centroid differs by 0.67%, while patch RMS differs by 12.1%.
The latter is NOT converged to 1%; finer independent spatial controls remain
necessary. The largest base energy-invariant residual was 0.000619 V.
All eight native/symmetry-reduced cases also passed; compared to direct Python
all-sector integration, maximum corresponding impact distance differed by
3.8e-6 nm, and maximum RMS-shift difference was 3.8e-7 nm.
Separate path energy/impact/current data are archived, not normalized to 10 nA.

Run the selected independent group control with:

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python viz/ev07f.py --gaps 80 --cases single --laws energy_resolved --mesh 48 --azimuth 24 --paths --groups 12 --angular-groups 8 --native --workers 1 --output build/ev07f-path-g12
```

## Conclusion

Even with equal mean, peak depression and integrated depression area, different
azimuthal maps have different local fields and nonlinear current responses.
The Fourier formulation exactly recovers the previous zero-beam limit.
The vacuum calculation is a controlled comparison, not a fit to measured
10 nA data. A full non-axisymmetric beam Poisson solve and spatial convergence
study are needed before concluding that these current rankings or footprint
shifts persist with beam feedback.

Data: [scan](scan.csv), [mesh64](mesh64.csv), [az48](az48.csv),
[EV-07E moving/fixed Poisson at equal30](axis-poisson.csv),
[path forward scan](path-scan.csv), [path metrics](paths.csv), [impact points](impacts.csv),
[12-group metrics](path-g12.csv), [12-group impact points](impacts-g12.csv),
[native metrics](paths-native.csv), [native impact points](impacts-native.csv).
