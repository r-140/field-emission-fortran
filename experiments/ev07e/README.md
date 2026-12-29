# EV-07E · Localized work-function patches and re-traced trajectories

## Problem definition

EV-07D established that a spatial work-function map changes both the local
barrier and the vacuum electric field. Does size, contrast or location of a
low-work-function region determine its contribution to emission? Is it adequate
to retain the original ballistic paths when the patch field is nonuniform?

## Goal

Separate width, contrast, location and integrated depression area at fixed cap
mean, and compare the fixed-path EV-06 model with the self-consistent moving
EV-06D solver. Preserve planar MG, curved MG, energy-resolved WKB with Kemble
transmission and EV-05/06B/06D reference currents. Do not fit measured currents
in forward calculations.

## Short theory

A metallic cathode is equipotential on the Fermi reference, but the vacuum-side
energy is not constant if its local dipole changes:

D = φ_ref − U_vac (numerical volts with energy in eV),
D(s) = φ_ref − φ(s), D(anode) = V_vac.

Solve the patch-only Laplace boundary response on the same axisymmetric mesh,
then add the Poisson beam response with homogeneous perturbation boundary values.
The local barrier uses φ(s) − [D(x) − D(s)] = φ_ref − D(x) before adding the
image interaction and subtracting the normal energy. The patch contribution to
the surface field is the normal derivative in vacuum, not the single-layer
coefficient.

For group k, the classical launch energy at the finite launch offset and the
transport energy invariant are K/e = D(x) − D(s_k). Using a common zero for
every group introduces a spurious initial energy proportional to the local
work-function excursion. Integrate the updated vacuum field to the anode.
Stationary charge on each residence-time node is proportional to group current
times residence time (EV-06D).

The synthetic profile is a reflected Gaussian in cap arc length with a smooth
taper at the cap edge. Subtract the taper-weighted area mean and normalize its
positive lobe to unity before multiplying by the signed peak excursion. This
retains a constant discrete cap-area mean without clipping the compensating
halo. Define the depression-equivalent area as

A_φ = ∫_cap max(0, φ_ref − φ)/Δφ dA.

Unlike I/Jmax, this is a property of the input map, not emission.
An off-axis annular patch occupies a different area than a centered patch with
the same meridional width; matching A_φ provides a separate location control.

## Experiment description

- EV-02 reference sphere-on-cone, R=4 nm; 5 and 80 nm anode gap at measured
  10 nA crossings (27.492 and 56.7724 V terminal).
- Constant area-weighted cap mean 4.94 eV; flank and back at the same value.
  Peak excursions 0.125, 0.25, 0.50 eV; representative clean-W endpoint bounds
  4.44 to 5.44 eV, as in [EV-07D](../ev07d/README.md) (Derry et al.,
  [2015](https://doi.org/10.1116/1.4934685)). These bounds inform a sensitivity
  study, not measured tip composition.
- Width parameter 1, 2, 4 nm (Gaussian FWHM before taper and compensation);
  center arc 0, 1.5, 3 nm. Base is 2 nm, 0.50 eV depression at the pole.
  One-factor scan and opposite-sign high-apex control plus uniform reference.
- Compare local-barrier-only ablation and local barrier plus physical patch field;
  apply inverse EV-07 conditional diagnostic at 10 nA (102 cases).
- Match depression-equivalent area against the 4 nm centered map, solving for
  annular widths at 1.5 and 3 nm (36 cases per mesh).
- Forward fixed-path vs moving Poisson: uniform/base all three laws, narrow and
  ring30 energy-resolved at both gaps: 16 combinations. Additional two
  group-resolution checks at 5 nm.
- Base n=64 cap panels, 2n flank, n back; 12 groups, 16 Gauss residence nodes,
  0.16 nm normal launch offset and 0.12 nm charge softening. Repeat narrow/ring30
  and matched-area calculations at n=96; independently repeat two forward cases
  at 24 groups. Vary one numerical parameter at a time.

## Implementation

- [EV-07E driver and decorators](../../viz/ev07e.py): map controls, area
  matching, separate scan/forward tables and RMS path comparisons.
- [EV-07D](../../viz/ev07d.py): shared PatchBoundary, now also providing local
  launch-energy references and static patch single-layer coefficients.
- [EV-06D transport](../../viz/ev06d_transport.py): optional per-group energy
  origin; previous uniform solver uses zero by default.
- [EV-06 fixed-path solver](../../viz/ev06_tip.py): overridable charge-only
  screening diagnostic.
- [Regression tests](../../test/test_ev07e.py): map mean, bounds, area, gauge
  invariance, moving boundary/uniform limits and archived CSV.

Run from repository root (use setup first if dependencies are not installed):

```bash
bash scripts/experiment.sh setup
EV07E_WORKERS=4 bash scripts/experiment.sh ev07e
# Forward controls (optional C compiler for EV-06D native ring kernel)
export OPENBLAS_NUM_THREADS=1
.venv/bin/python viz/ev07e.py --mode transport --native --workers 4 --cases uniform base --output build/ev07e-transport
.venv/bin/python viz/ev07e.py --mode transport --native --workers 4 --cases narrow ring30 --laws energy_resolved --output build/ev07e-transport-extra
.venv/bin/python viz/ev07e.py --cases narrow ring30 --mesh 96 --output build/ev07e-mesh96
.venv/bin/python viz/ev07e.py --cases wide equal15 equal30 --output build/ev07e-area
.venv/bin/python viz/ev07e.py --cases wide equal15 equal30 --mesh 96 --output build/ev07e-area96
.venv/bin/python viz/ev07e.py --mode transport --native --workers 2 --cases narrow ring30 --gaps 5 --laws energy_resolved --groups 24 --output build/ev07e-transport-g24
OPENBLAS_NUM_THREADS=1 python3 -m unittest discover -s test -p 'test_ev07e.py' -v
```

The driver combines terminal conditions with the EV-05 contact and series
resistance; without --native the original Python kernel is used.
The archive merges the two forward batches and includes depression-area
metadata for the original scan, calculated from the archived mesh and map.

## Assumptions and compromises

- Axisymmetry: displaced patches are complete annuli, not isolated facets or
  point defects. The compensated profile is not a measured microscopic map.
  The smallest matched annulus (width parameter ~0.62 nm) approaches atomic
  length scales where the continuum local-barrier approximation requires
  microscopic validation. Equal mean/peak/integral does not mean equal shape.
- Target-conditioned diagnostics use unmasked current at the charge state
  carrying the prescribed 10 nA. The required fraction is an inverse
  uniform-coverage diagnostic and not a measured area or forward prediction.
- Forward paths use classical, normal launch and stationary grouped electron
  flow; image interaction is included in tunneling, not as the electron's own
  image force in transport. Launch and softening are inherited approximations.
  Fixed controls use original uniform-reference paths with patch-aware energies,
  not independently traced patch-only paths.
- Planar and curved MG retain EV-04C validity limitations. Energy-resolved
  WKB/Kemble is a semiclassical reference, not exact scattering.
- Mesh and group pairwise checks are sensitivity checks, not independent
  three-level convergence over all patch parameters. Near-surface normal
  derivatives and launch offsets have separate uncertainties.

## Results

![Width, contrast and location sensitivity](sweep.png)

All 102 baseline conditional rows, 36 matched-area rows, 24 refined narrow/ring30
rows and 36 refined matched-area rows returned ok. All 16 forward cases
and two group refinements passed fixed, moving and path-control status checks.

At 5 nm, the energy-resolved conditional diagnostic gives:

| Map | Local only: unmasked/10 nA | With patch field |
|---|---:|---:|
| Uniform | — | 1975.1 |
| Width 1 nm | 2183.8 | 2091.1 |
| Width 2 nm | 2671.6 | 2406.1 |
| Width 4 nm | 3727.0 | 3142.0 |
| Ring at 1.5 nm, width 2 nm | 4657.7 | 3668.6 |
| Ring at 3 nm, width 2 nm | 3620.8 | 2788.4 |

The negative pole field correction is -1.55, -0.85 and -0.53 V/nm for
the three centered widths. The local-only ablation therefore overestimates
the enhancement; it is not a physically complete boundary condition.

At equal depression area (~9.853 nm² at n=64), the ranking changes:

| Center arc (nm) | Resolved width (nm) | Ratio at 5 nm | Ratio at 80 nm |
|---:|---:|---:|---:|
| 0 | 4.000 | 3142.0 | 1271.9 |
| 1.5 | 1.200 | 2995.5 | 1226.6 |
| 3 | 0.623 | 2128.9 | 1018.6 |

All entries include patch field and use energy-resolved tunneling. A wide annulus
at fixed meridional width may look stronger than the pole patch simply because
it covers more effective depression area; once the area is controlled the
centered region outperforms these annuli at both gaps. Changing width to match
area also changes the patch field, so this is not a pure translation experiment.

### Forward transport

| Gap (nm) | Map | Moving current (µA) | Patch-only RMS impact shift (nm) | Additional beam RMS shift (nm) |
|---:|---|---:|---:|---:|
| 5 | Uniform | 18.776 | 0 | 0.0050 |
| 5 | Base | 22.431 | 0.0310 | 0.0073 |
| 5 | Narrow | 19.768 | 0.0200 | 0.0057 |
| 5 | Ring30 | 26.147 | 0.1056 | 0.0071 |
| 80 | Uniform | 8.688 | 0 | 0.1048 |
| 80 | Base | 9.699 | 0.3802 | 0.1293 |
| 80 | Narrow | 8.935 | 0.2243 | 0.1106 |
| 80 | Ring30 | 13.141 | 1.2074 | 0.1584 |

Energy-resolved rows, no fit. RMS is weighted by converged group currents.
Patch-only is relative to empty uniform field at the same final vacuum voltage;
beam is relative to empty patch field at that voltage. These RMS values cannot
be added linearly. All three laws' forward rows are archived. Largest relative
change in total current between fixed-path and moving models: 0.01093%.
Largest recorded moving energy residual: 0.000677 V, flux-balance residual
below 3e-16. Small current differences do not imply identical spatial current
distributions at the anode.

### Numerical sensitivity

- n=64 to 96: largest relative unmasked-current change 0.220% in the
  narrow/ring30 scan, 0.181% in matched-area rows.
- 12 to 24 groups at 5 nm, energy-resolved: changes in moving current
  are 0.00675% (narrow), 0.04355% (ring30). Patch-only RMS impact shifts
  change from 0.02004 to 0.01775 nm and 0.10559 to 0.10862 nm respectively.
  The former differs by ~11.4%; spatial observables thus need further
  independent refinement even though scalar currents are stable.

Data: [scan](scan.csv), [mesh96](mesh96.csv), [matched area](matched-area.csv),
[matched area mesh96](matched-area-mesh96.csv), [transport](transport.csv),
[group refinement](transport-g24.csv). Currents are in nA in the CSV files.

## Conclusion

The patch field partially counteracts the local barrier advantage; the result
depends on both shape and position. Comparing annuli by meridional width alone
can give misleading location rankings. Self-consistent changes in total current
from moving the represented paths are small at the tested points, but the
patch-only spatial shifts on the anode can be appreciable. None of these
synthetic maps resolves the measured-current discrepancy. This comparison is
limited to the stated numerical model and sensitivity scope, not a reconstruction
of actual surface chemistry. Further steps should introduce 3D patches,
independent source and trajectory refinement for spatial observables and
independently characterized work-function maps.
