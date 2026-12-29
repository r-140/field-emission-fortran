# EV-07G · Three-dimensional stationary Fourier-Poisson

## Problem definition

EV-07F compared synthetic nonaxisymmetric work-function patches with a
zero-beam-charge Laplace field. The difference in predicted currents between
maps was smaller than the EV-07E space-charge correction. Does the
self-consistent nonaxisymmetric space charge screen emission asymmetry and
change the electron footprint at the anode?

## Goal

Extend EV-07F by solving the electron-source Poisson response in every retained
azimuthal mode. Iterate emission, circuit voltage, represented electron charge,
and 3D trajectories to a stationary fixed point. Preserve planar MG, curved MG,
and energy-resolved WKB/Kemble, the same work-function maps, and zero-charge,
fixed-path and moving-path controls. Recover the EV-07E axisymmetric solver
with identical numerical resolution. Separate emission redistribution from
deflection by the beam field.

## Short theory

Use the EV-07F numerical extraction potential D, in V, with anode value V_vac.
The cathode vacuum-side boundary is D(s)=phi_ref−phi(s). The negative beam
charge rho satisfies the Poisson equation laplacian(D)=−rho/epsilon_0.
A positive expected electron count q denotes a *negative* physical source
charge −e q. Its extraction-potential contribution is minus the Coulomb
magnitude, including the opposite planar anode image.

For launch group g and Gauss time node l:

    q_g,l = I_g delta_t_g,l / e.

In the code, current is nA and time fs, so the conversion factor is
10^(-24)/e. This is a stationary ensemble's expected residence population,
not an integer particle count or a time-dependent particle-in-cell scheme.
The group flux is the integral of the local density over its assigned
meridional panels and angular sectors. The flank current is included in
the circuit but its unrepresented charge is explicitly bounded.

Each source node has spatial Plummer softening a and a nonnegative azimuthal
Fejer mollifier of finite harmonic order M. Its normalized angular Fourier
coefficient is

    f_m = [1 − m/(M+1)] exp(−i m alpha_g,l),  0 <= m <= M.

In particular f_0=1: the charge of each node is conserved. This is a 3D
regularized density, not a set of unsmoothed point electrons. The harmonic
cutoff and angular mollifier are physical/numerical source controls and
changing M changes both. The softened angular mean kernel and derivatives
are evaluated using the EV-07F elliptic/hypergeometric representation;
its source-radius factor is omitted for a unit-count volume source and
included in the existing meridional Gauss surface weights.

For each m, let A_m be the EV-07F single-layer surface matrix, b_m the
direct beam magnitude at the cathode, and sigma_patch the specified
patch density. Then the homogeneous beam boundary solution is

    A_m sigma_ind,m = b_m,
    sigma_total,m = sigma_patch,m + sigma_uniform,m − sigma_ind,m.

The total extraction potential is V_vac minus the total single layer and
direct beam magnitude. At the anode, every image pair cancels. At the
cathode the direct beam contribution cancels the induced layer mode by
mode. Poisson response can therefore include azimuthal components even
with an axisymmetric geometric conductor.

For normal-barrier emission, use D(x)−D(s) and the inherited image barrier;
reconstruct the entire field around each surface ring. The default local
normal-field correction from beam charge uses −sigma_ind, as in EV-06D/E.
The alternative --physical-normal extrapolates the actual vacuum derivative
of induced layer plus direct charge. Their discrepancy is recorded because
the Plummer smoothing has nonzero tails inside the conductor; the two
forms are not necessarily identical numerically.

Electron trajectories obey dv/dt = (e/m_e) grad(D); conserve
K/e = D(x)−D(s_launch) with the EV-07F local vacuum reference. Reintegrate
the represented 3D paths to their first anode hit, and recompute residence
weights and positions. The fixed-path comparison instead retains the
Laplace trajectory locations, reweighting residence time by the square
root of the ratio of empty to charged kinetic energy; it is not a Newton
trajectory in the charged field.

The stationary solve requires simultaneous relative residuals of current,
charge and flight time < 2e-4 and position residual < 0.01 a (at default
tolerance). ODE energy invariance and conductor/anode boundary residuals
are checked separately. Compare the direct and image charge contributions
with independent native kernel tests. A fixed-path solution may be used
only as a numerical warm start of the moving solver; all its paths are
then re-integrated, with the same independent convergence criteria.

## Experiment description

- Same EV-07F representative clean-W work-function maps (4.94 eV cap mean,
  4.44–5.44 eV bounds; Derry et al.,
  [2015](https://doi.org/10.1116/1.4934685)), equal integrated peak-depression
  control for ring, single and opposing pair. These are synthetic maps.
- EV-02 geometric sphere-on-cone cathode, 4 nm cap radius, 5 and 80 nm gap at
  the measured 10 nA crossing voltages. EV-05 contact drop and shank
  resistance are retained; solve actual forward current, no measured-current
  normalization. The Laplace comparison is recomputed at the same numerical
  resolution instead of comparing different meshes.
- Base n=32 cap, 2n flank, n back panels; 24 azimuth samples. M=6 (modes 0..6),
  4 meridional by 12 angular trajectory groups, 12 Gauss time nodes. Inherited
  0.16 nm normal launch and 0.12 nm Plummer softening. Use all three emission
  laws and both fixed and moving Poisson paths.
- Old EV-07E zero/axisymmetric beam comparison at identical numerical
  resolution and common terminal biases. The axisymmetric limit keeps only
  m=0, exactly equivalent to the original regularized ring ensemble.
- Selected 80 nm single-patch WKB sensitivity checks of M and meridional
  group count. These are pairwise controls, not three-level convergence
  acceptance of the full 3D model.
- 3D optical comparison: Laplace footprint with Laplace emission weights;
  Laplace paths with final Poisson emission weights; new Poisson paths
  with the same final weights. Centroid displacement and footprint ratio
  distinguish intensity redistribution from trajectory deflection.
  First and second angular flux moments distinguish single and opposing
  patches.

## Implementation

- [Fourier Poisson and stationary solver](../../viz/ev07g.py).
- [Native Python binding](../../viz/ev07g_native.py) and [C kernel](../../viz/native/poisson_fourier.c).
  The optimized kernel evaluates analytic gradients and an absolutely
  convergent far-field series, and sums complex weights of exact symmetry
  copies at equal r,z. This does not omit any represented charge or mode.
- [EV-07F](../../viz/ev07f.py) maps, geometry, modal surface matrices, circuit,
  local planar/curved/energy-resolved emission evaluator.
- [EV-07D/E](../../viz/ev07e.py) axisymmetric same-resolution comparison.
- [Tests](../../test/test_ev07g.py) check angular mollifier positivity and
  normalization, independent softened kernel/derivatives, rotation,
  symmetry compression, zero charge and homogeneous Poisson boundary.

Run from repository root (a C compiler is required for the accelerated 3D
kernel):

```bash
bash scripts/experiment.sh setup
EV07G_WORKERS=4 bash scripts/experiment.sh ev07g
export OPENBLAS_NUM_THREADS=1
.venv/bin/python viz/ev07g.py --gaps 80 --cases single --laws energy_resolved --modes 10 --compare-fixed --workers 1 --output build/ev07g-m10
.venv/bin/python viz/ev07g.py --gaps 80 --cases single --laws energy_resolved --groups 6 --compare-fixed --workers 1 --output build/ev07g-g6
.venv/bin/python viz/ev07g.py --gaps 5 --cases single --laws planar_mg --physical-normal --compare-fixed --workers 1 --output build/ev07g-normal
OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s test -p 'test_ev07g.py' -v
```

The main matrix may take several minutes or longer, depending on CPU speed.
The --split-laws switch preserves intermediate case/law output as each job
finishes. CSV output records status, residuals, numerical resolution, and
model choice. Failed cases must not be interpreted as physical zero current.
The base axisymmetric reference was run before the optimized symmetry
compression and fixed-path warm start; the nonaxisymmetric runs used
the optimized implementation. Both solve the same fixed-point equations.

## Assumptions and compromises

- Full spatial dependence of the **represented** Fourier charge and field
  is retained, within finite harmonic order and regularization. The conductor
  shape itself remains axisymmetric. These are not atomically sharp 3D patches.
- The stationary source is represented by a finite set of classical normal
  launch groups. No time-dependent fluctuations, transverse velocity spread,
  electron-electron correlation, quantum exit distribution or self-image
  transport force. No claim of full kinetic phase-space convergence.
- Finite Fejer smoothing reduces high azimuthal harmonics; the intrinsic
  patch field itself is not Fejer-filtered. Group/residence and harmonic
  convergence are distinct.
- The physical normal derivative alternative is a numerical extrapolation
  with finite near-surface offsets. Zero-boundary coefficient correction
  matches EV-06D/E but need not exactly match this derivative.
- The old near-normal tunneling/image approximations and MG validity limits
  remain. The energy-resolved law is semiclassical WKB/Kemble, not exact
  scattering.
- The flank is included in circuit and total emission, but its charge is
  omitted if its fraction is below 0.005; otherwise the solve rejects the
  point. Footprint moments refer to represented cap flux.
- All axisymmetric and nonaxisymmetric fluxes are forwarded, not rescaled
  to a measured 10 nA or fitted work function. The examples remain far from
  measured current. Finite source and mesh sensitivities are not bounds on
  real microscopic tip emission.

## Results

All 48 combinations of 2 gaps, 4 maps, 3 laws, 2 path treatments reached
the stationary stopping criteria in 3–5 iterations (fixed-path warm
starts for the nonaxisymmetric moving cases). Across the base matrix,
maximum charge and current residuals are 1.651e-4 and 1.667e-4,
maximum flight residual is 1.845e-5, and maximum position residual is
0.001162 nm. The maximum cathode collocation residual is 4.45e-16 V
and the anode residual at the tested points is zero in floating-point
arithmetic. The maximum moving-path energy error divided by vacuum
voltage is 4.822e-5. Unrepresented flank current is at most 2.074e-5
of total (0.002074%). These are discrete consistency checks, not
continuum error estimates.

| Law | Moving Poisson reduction from Laplace (range) |
|---|---:|
| Planar MG | 12.05–13.90% |
| Curved MG | 4.51–5.59% |
| Energy-resolved | 4.04–4.90% |

Moving-path Poisson current differs from fixed-path Poisson current by
at most 0.01433% in this base matrix. That agreement does not imply
identical trajectories or fully converged optical observables.

### Energy-resolved forward currents

Each row uses the same patch distribution, circuit and terminal voltage
in both the Laplace and stationary Poisson calculations. The numbers are
model predictions in µA (not the measured 10 nA).

| Gap (nm) | Map | Laplace (µA) | Moving Poisson (µA) | Reduction (%) |
|---:|---|---:|---:|---:|
| 5 | Uniform | 19.594 | 18.656 | 4.79 |
| 5 | Ring | 21.131 | 20.175 | 4.53 |
| 5 | Single | 21.403 | 20.354 | 4.90 |
| 5 | Pair | 21.179 | 20.182 | 4.71 |
| 80 | Uniform | 9.013 | 8.649 | 4.04 |
| 80 | Ring | 10.135 | 9.694 | 4.35 |
| 80 | Single | 10.369 | 9.885 | 4.67 |
| 80 | Pair | 10.278 | 9.814 | 4.51 |

![Energy-resolved forward currents](currents.png)

All twelve axisymmetric moving cases (two gaps, uniform and ring, three
laws) reproduce EV-07E to within 3.220e-6 relative current error at the
same resolution. This checks reduction to the old model, not the physical
accuracy of either model. The same-mesh Laplace comparison includes the
EV-07F patch field in all cases.

### Anode optics

The centroid x coordinate in the single-patch case is positive, along the
chosen patch azimuth; uniform, ring and opposing-pair centroids vanish by
symmetry. Distinguish the reweighting-only centroid from the result after
reintegrating the paths.

| Gap (nm) | Map | Laplace centroid x (nm) | Poisson centroid x (nm) | Path-only centroid shift magnitude (nm) | Impact RMS displacement (nm) | Axis ratio, Laplace → Poisson |
|---:|---|---:|---:|---:|---:|---|
| 5 | Uniform | 0 | 0 | 0 | 0.004686 | 1 → 1 |
| 5 | Ring | 0 | 0 | 0 | 0.003985 | 1 → 1 |
| 5 | Single | 1.519929 | 1.501420 | 0.000419 | 0.004786 | 1.056264 → 1.055088 |
| 5 | Pair | 0 | 0 | 0 | 0.004482 | 1.201076 → 1.197820 |
| 80 | Uniform | 0 | 0 | 0 | 0.098966 | 1 → 1 |
| 80 | Ring | 0 | 0 | 0 | 0.099254 | 1 → 1 |
| 80 | Single | 15.45812 | 15.22231 | 0.002358 | 0.112171 | 1.041944 → 1.041446 |
| 80 | Pair | 0 | 0 | 0 | 0.106145 | 1.175666 → 1.173058 |

![Flux-weighted grouped anode impacts](impacts.png)

Marker sizes and colors are relative to the maximum flux within each
individual map and model. They are grouped impact points, not reconstructed
continuous beam-intensity profiles. In both gaps, redistribution of
emission weights accounts for most of the single-patch centroid shift.
Actual path deviations are larger at the long gap. The expected cap beam
population is approximately 0.38–0.42 electrons at 5 nm and 1.55–1.78 at
80 nm, emphasizing the ensemble interpretation of the stationary model.

### Independent resolution and derivative sensitivities

For the 80 nm single-patch energy-resolved case, one parameter is changed
at a time; the other controls are kept at the base values.

| Quantity | Base | M=10 (from 6) | Meridian groups=6 (from 4) |
|---|---:|---:|---:|
| Current (µA) | 9.884958 | 9.883615 | 9.871043 |
| Centroid x (nm) | 15.22231 | 15.20263 | 14.08641 |
| RMS path impact shift (nm) | 0.112171 | 0.112862 | 0.122255 |
| Footprint axis ratio | 1.041446 | 1.041401 | 1.040843 |

The current changes by -0.0136% with M and -0.141% with the group count;
the centroid changes by -0.129% and -7.46%, respectively. The RMS
displacement changes by +0.616% and +8.99%. Thus stable forward current
does not establish convergence of the anode optics. These are pairwise
sensitivity checks, not extrapolated errors or convergence orders. M also
changes the positive angular source filter, so its study is not purely a
spectral truncation test.

The 5 nm single-patch planar MG moving solution changes from 63.65422 µA
to 63.81294 µA (+0.249%) when using the extrapolated vacuum-normal
derivative instead of the legacy surface-density correction. This is
a sensitivity check at one operating point, not validation of either
gradient treatment for all emission laws.

### Artifacts

- [scan.csv](scan.csv): base case, gap, law, method and solver diagnostics.
- [history.csv](history.csv): iteration-by-iteration current, charge, position,
  flight time, boundary and energy residuals.
- [impacts.csv](impacts.csv): 384 energy-resolved cap impact groups, fluxes,
  Laplace comparison positions and flight times.
- [sources.csv](sources.csv): 4608 energy-resolved Gauss residence nodes on
  final trajectories, positions, time weights and expected electron counts.
- [axis-scan.csv](axis-scan.csv): separate axisymmetric reference checkpoint.
- [m10.csv](m10.csv), [g6.csv](g6.csv),
  [physical-normal.csv](physical-normal.csv): independent sensitivities.

## Conclusion

The finite-harmonic stationary model extends the previous axisymmetric
Poisson and 3D zero-charge calculations without replacing them. Within
the present representative W maps and forward operating points, space
charge modestly reduces the WKB current; redistribution of emission weights
dominates the centroid shift, while path deflection becomes more visible
over the longer gap. The opposing pair preserves a zero centroid but
produces a noncircular footprint.

Do not infer a quantitative electron-optical convergence limit from
current convergence alone. The next stage should separately refine the
meridional mesh, cap and angular grouping, azimuthal surface sampling,
harmonic filter, residence quadrature, launch/softening and trajectory
integration, with acceptance criteria for current, centroid, second moments
and path displacement. A measured microscopic work-function distribution
and physical operating-point validation remain open.
