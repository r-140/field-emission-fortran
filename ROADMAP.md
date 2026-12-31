# Roadmap

**Current development: EV-07 source convergence; [MV series audit](experiments/mv-audit/README.md).**
Keep the historical FN/MG controls and distinguish physical validation from numerical convergence.

Status as of 29 December 2026. Checked items describe completed calculations or
implemented features within their stated domain, not unrestricted experimental accuracy.

## 0. Documentation and development

- [x] Define the [model and scope](README.md), [architecture](docs/architecture.md) and [theory](docs/theory.md).
- [x] Document the [experiments](experiments/README.md), assumptions, reference data and reproduction commands.
- [x] Add [VS Code build, test, plot and GDB tasks](docs/vscode.md) and persistent module interfaces for the linter.
- [x] Document [Spindt arrays](docs/theory/spindt.md). Gate electrostatics remains a future experiment.

## 1. Planar Metal Emitter

- [x] Provide an [fpm manifest](fpm.toml), [CLI](app/main.f90) and [reproducible example](README.md) at 3 GV/m and 4.5 eV.
- [x] Compute elementary Fowler–Nordheim (FN) [log current density](src/emission.f90).
- [x] Check the [triangular-barrier WKB exponent](test/test_triangular_barrier.f90) and [plot the barrier, current density and FN curve](viz/plot_planar.py).
- [x] Verify [monotonicity and the analytic FN slope](test/test_planar_emitter.f90).

## 2. Tip Geometry

- [x] Implement the [rounded cone](src/geometry.f90) and [test the tangent junction](test/test_tip_geometry.f90).
- [x] Solve the [axisymmetric Laplace problem](src/laplace.f90) with Gauss–Seidel and SOR. Compare staircase and intersection boundaries.
- [x] Verify [parallel plates](test/test_laplace.f90), [voltage scaling](test/test_tip_grid.f90) and [outer-boundary sensitivity](example/tip_laplace.f90).
- [x] Compare [cosine and reconstructed normal fields](experiments/cap-laplace/README.md) at matched pole field.
- [x] Verify [curvature correction on concentric spheres](test/test_spheres.f90). Estimate the limiting cap current by [Richardson extrapolation](experiments/cap-convergence/README.md).
- [x] Integrate the [cap and cone separately](experiments/surface-profile/README.md) and report total current, effective area and cumulative emission distances.

### Numerical baseline for the next experiment

Grounded W tip, 4.55 eV, 100 nm apex radius, 400 nm height, 15° half-angle,
200 nm apex-to-anode gap, 100 V and 800 nm outer radius. Use 8192 rings
per band. Keep the **1% pole-field and 5% total-current** mesh-change targets.

| Quantity | 72 cells per radius | Change from 48 cells |
| --- | ---: | ---: |
| Corrected pole field | 1.17857 GV/m | +0.0213% |
| Total FN current | 3.29570e-28 A | +0.9063% |
| Cone current alone | 1.32938e-48 A | −5.84% |
| Effective area | 1884.83 nm² | −0.34% |
| Arc length supplying 99% of current | 51.45 nm | −0.067% |

Sources: [field convergence](experiments/cap-convergence/reference.csv) and
[full-surface currents](experiments/surface-profile/reference.csv).
The total meets both mesh targets. The cone contributes about 4e-21 of the
total. Its separate current is an order estimate. Mesh changes do not bound
physical model error.

- [ ] Refine the junction and base treatment before claiming 5% convergence for the cone alone.

### Tip Emission Experiments

- [x] Run the [W, Mo and Pt sweep](experiments/cap-sweep.md) over 3–5 GV/m and plot the integrated currents.
- [x] Calibrate [Madanat radius scaling](experiments/tungsten-madanat/README.md) on W1. The W2 prediction exceeds the reported slope magnitude by 68.53%. Absolute I–V validation remains open.

## Original FN/MG experiment plan

### Cold Murphy–Good emission from the same tungsten tip

**Question.** How much does image-charge attraction change the predicted current
and the extent of the emitting region when the vacuum field is held fixed?
Start with the zero-temperature, locally planar model described in the
[barrier and current derivation](docs/theory/murphy-good.md) and [Murphy and Good (1956)](https://doi.org/10.1103/PhysRev.102.1464).

The original plan has been superseded by the controlled MV sequence:
- The [ring integrator](src/cap_current.f90) accepts an optional emission-law callback; FN remains the default.
- [MV-01](experiments/mv01.md) and [MV-02](experiments/mv02.md) implement planar SN roots, action/prefactor and local-density comparisons; the [MG tests](test/test_murphy_good.f90) cover the numerical controls.
- [MV-03](experiments/mv03.md) provides the independent slope and curvature calculation.
- [MV-04](experiments/mv04/README.md) and [MV-05](experiments/mv05/README.md) provide matched-field surface profiles, cap/flank integrals, effective areas and current quantiles, with separate grid and surface-quadrature checks.

The original 32/48/72-grid calculation is not implied by the later 16/32/48 matched-field controls; repeat that particular baseline only if needed for a direct historical comparison. Remaining work is tracked in the [MV audit](experiments/mv-audit/README.md), not a duplicate next-experiment checklist.
Curvature of the tunneling barrier, finite temperature and space charge are
separate extensions. Agreement between models is not an acceptance criterion.

## 3. Visualization and First Experiment

- [x] Plot [surface field, log-scale current density, ring contributions and cumulative fraction](viz/plot_surface.py). Record pole field and total current.
- [ ] Add a Tkinter input form, axial geometry cross-section and field-magnitude map.
- [ ] Compare two cone half-angles at fixed apex radius, height, gap, voltage and work function. Overlay field and density profiles and tabulate currents and mesh changes.

The first release is complete when the two geometries can be reproduced from
two CLI configurations and viewed in the Python interface.

## 4. Further metal experiments

- [ ] Assess curvature of the tunneling barrier at small radii separately from the numerical surface derivative.
- [ ] Digitize the published tungsten I–V curves and compare the slopes and absolute currents. Report sensitivity to the apex radius and work function.
- [ ] For a single-crystal tungsten tip, reuse the same surface field to compare emission with a constant work function and with a work function that depends on the local surface orientation relative to the crystal lattice. Compare the surface current density maps, the location of peak emission, and the total currents.
- [x] [EV-01](experiments/ev01/README.md) · Import Li et al. Fig. 2a–b, verify FN coordinates and compare measured voltages at fixed current.
- [ ] Extend the independent [tungsten nanogap](experiments/tungsten-nanogap.md) prediction beyond the 4 nm data set in EV-02.
- [ ] Import the [gated molybdenum](experiments/molybdenum-gated.md) data and run the comparison once the geometry includes the extraction gate.

### Geometry, temperature and thermal stability

- [ ] Sweep height h, base diameter D and apex radius r_a for W, Mo and Pt. Report h/D and h/r_a separately, together with field enhancement, total current and effective emission area.
- [ ] Compare the finite-temperature Murphy–Good correction with numerical integration over electron energies. Recover the cold limit and map the field and temperature range where the current error stays below 5%.
- [ ] Validate steady heat conduction against a cylinder with a fixed base temperature, insulated sides and a prescribed heat flux at the top.
- [ ] Solve for the vector current density inside the tip. With the outward normal n and positive emitted current density J, impose j·n = −J. Check current conservation at the base before adding volumetric Joule heating ρ(T)|j|².
- [ ] Add Nottingham heat flux at the surface. Compare apex temperatures with and without this term and locate any change in its sign.
- [ ] Couple emission and heat transport under DC and pulsed bias. Track I(t) and peak temperature after a small thermal perturbation. Verify energy balance, mesh and time-step convergence before classifying a growing perturbation as thermal runaway.

### Physical model validity and selection

- [x] [EV-02](experiments/ev02/README.md) · Compare uncorrected FN and cold MG with Li et al. at eight gaps using a sphere-on-cone Laplace solution.
- [x] [EV-03 · Geometry sensitivity](experiments/ev03/README.md) · Reuse the EV-02 electrostatic solver and emission laws. Vary apex radius, flank slope, arc extent and height individually at the EV-01 current-crossing voltages. Independent numerical reference completed; default Fortran reproduction remains open.
- [ ] Reproduce EV-03 using its unchanged Fortran emission integrator and compare valid rows with the independent reference before closing validation.
- [x] [EV-04A/B · Curved tunnelling barrier](experiments/ev04/README.md). Independent reference at matched local field on an isolated sphere (planar limit verified), and at the 24 EV-03 crossing voltages using the actual BEM potential along cap normals, spherical image and sphere-plane image ablations. The cone retains planar MG. No empirical correction.
  - [ ] Reproduce the Fortran WKB integration and unit tests locally; compare all valid rows with the checked-in reference. Run the 175-point EV-02 primary raw-data comparison using the optional input and retain masks.
  - [ ] Extend the image Green function to the full sphere-on-cone cathode, and assess the normal-path approximation. A small action is a validity diagnostic, not numerical mesh error.
- [x] [EV-04C · Cold MG validity](experiments/ev04c/README.md). Map 1%, 5%, 10% errors of the tangent/exponential current against finite-energy numerical WKB + Kemble integration for planar and spherical controls. Repeat at all EV-04B crossing voltages without fitting or replacing the baseline; test exact transmission on independent smooth barriers.
  - [ ] Reproduce the Fortran energy integral and tests. The 5% map is relative to the semiclassical reference, not a bound for the actual Schrödinger scattering problem. Validate microscopic matching, the near-top/above-barrier regime and real cathode transmission before interpreting absolute accuracy. EV-05 must retain this uncertainty and the EV-04C reference.
- [x] [EV-05 · Voltage losses](experiments/ev05/README.md). Preserve all three EV-02/04B/04C laws and use the same self-consistent contact/Ohmic circuit decorator. Test the work-function difference and bulk-shank resistance independently; quantify required pointwise losses and evaluate separate diagnostic fits on withheld gaps/current levels. Python reference completed; a constant series resistor and ordinary W–Au contact offset cannot explain the discrepancy at all crossings.
  - [ ] Reproduce the Fortran circuit solver and unit tests; characterize actual circuit/lead resistance, voltage reference and tip conductivity independently before interpreting any fitted loss. Expand to the 175-point raw-data set; retain the no-fit controls for space-charge and other hypotheses.

- [x] [EV-06 · Vacuum space charge](experiments/ev06/README.md). Exact classical planar transport control, fixed-path BEM Poisson response at all 24 measured nanogap crossing biases for the three EV-05 laws, and independent prescribed-current diagnostic. Python reference completed; classical frozen-path screening reduces model current but cannot explain the discrepancy at these points.
  - [ ] Reproduce the Fortran planar batch and tests. Validate independent source/launch convergence and microscopic injection before treating tip vacuum-solver selection as certified.
  - [x] [EV-06D · Stationary Poisson and re-traced trajectories](experiments/ev06d/README.md). Independently re-integrate the represented cap beams in the updated field; compare with the three preceding fixed-path laws. All 24 combinations at the 10 nA crossing converged in the base-mesh Python reference. [Full base matrix](experiments/ev06d/validation/README.md): 72/72 resolved. [Independent scalar acceptance](experiments/ev06d/independent/README.md): 24/24 passing three-level studies at 5 and 80 nm, 10 nA, all three laws. Combined source sensitivity, wider independent coverage, microscopic injection and multiple-stream transport remain open.

- [x] [EV-07A–C · Work function and active-area diagnostic](experiments/ev07/README.md). Preserve the three laws and EV-05/06B/06D controls; compare a representative high clean-W work function and distinguish its barrier and contact effects. Target-conditioned inverse coverage at all eight 10 nA crossings cannot identify a physical emission spot. Forward and inverse uniform-work-function checks at the extreme gaps preserve the discrepancy for clean W(110). Results remain model-dependent; the fixed-source EV-06D scalar acceptance at extreme 10 nA gaps is separate from full physical validation.
  - [x] [EV-07D · Spatial work-function maps and patch fields](experiments/ev07d/README.md). Two smooth equal-mean axisymmetric maps, four local/patch ablations and uniform controls; all three emission laws at eight 10 nA crossings. Forward and 64/96-panel checks at extreme gaps.
  - [x] [EV-07E · Localized patches and re-traced trajectories](experiments/ev07e/README.md). Synthetic equal-mean width, contrast and location sweep; independent equal-depression-area control; patch-aware self-consistent trajectories at the extreme 10 nA gaps. Retain all three laws and distinguish conditional diagnostics from forward currents.
  - [x] [EV-07F · Three-dimensional work-function maps](experiments/ev07f/README.md). Fourier boundary-element Laplace solution and 3D ballistic transport; match pole-ring/isolated/opposite-patch contrast and depression area, isolate the local barrier from the patch field, recover EV-07E zero-beam axisymmetric controls and preserve all three laws. Three-dimensional self-consistent Poisson is addressed in EV-07G.
  - [x] [EV-07G · 3D Fourier-Poisson and moving trajectories](experiments/ev07g/README.md). Finite-harmonic, positive-mollified stationary beam charge with cathode/anode Dirichlet response, all three laws and fixed/moving path controls; recover EV-07E on the same axisymmetric mesh. Report separate emission redistribution and trajectory deflection at the anode.
  - [x] [EV-07H · Independent 3D convergence and sensitivity runner](experiments/ev07h/README.md). Three levels per control, independent current/charge/optics gates, stationary-residual validation and checkpointed pilot; retain all three laws in the full campaign.
  - [x] [EV-07I · Current-weighted/adaptive launch quadrature](experiments/ev07i/README.md). Preserve the geometric midpoint source; update flux-weighted positions and weights self-consistently, concentrate adaptive blocks in active regions, and compare the EV-07H optical gates with matched launch references. The 5 nm 6/8/12 meridional and 24/32/48 mesh studies pass at fixed angular grouping; angular compression remains limiting.
  - [x] [EV-07J · Coupled angular/meridional source convergence pilot](experiments/ev07j/README.md). Independently refine K, trajectory angular grouping including unmerged cells, and the Fejer harmonic density; evaluate long-gap meridional resolution, a targeted coupled study, and additive full-covariance contributions of peripheral source groups. Separate stationary-solver success from optical acceptance.
  - [x] [EV-07K · Moment-aware meridional source quadrature pilot](experiments/ev07k/README.md). Two positive nodes per block preserve discrete arc moments through degree three; compare equal node budgets and a fixed vacuum leverage monitor. All new 5 nm 4/6/8 and 6/8/12 optical studies pass. The EV-07L follow-up below tests independent and coupled unmerged angle/meridian resolution and a long-gap moment series; the all-law matrix remains open.
  - [x] [EV-07L · Coupled moment-quadrature convergence pilot](experiments/ev07l/README.md). Independent meridional and unmerged azimuthal refinements and joint 4/24/24 → 6/36/36 → 8/48/48 at fixed M=6 pass the current, charge and optics criteria for the 5 nm pair WKB case. The merged-angle 80 nm G4/6/8 moment study: current pass, charge pass, optics pass. Full cross-law/physical-source validation remains open.
  - [ ] Complete the EV-07J/L full cross-law/cross-gap matrix, finer 72-sector and 12-node studies and joint source controls; refine the low-current tails and independently validate launch offset/energy and regularization. Expand the 2/10/50 nA sweep before claiming optical convergence; introduce measured microscopic orientation/work-function maps and validate emitting area. Retain no-fit forward and inverse cases separately.

Separate the image interaction of a tunnelling electron with the metal from screening by the emitted beam. First prescribe the local normal field, then fix electrode voltages and let the field respond. Use elementary triangular-barrier FN and zero-temperature Murphy–Good (MG) with the Schottky–Nordheim barrier and full prefactor. Hold the supply model and emitting surface fixed. MG provides a comparison within these assumptions.

- [ ] **MV-01 · Material and barrier sweep.** Start with W, Mo and Pt using the project work functions. Extend to Au, Cu, Al, LaB₆ and Cs with documented surface conditions where the metallic model applies. Sweep work function from 2 to 6 eV and local field from 0.1 to 10 V/nm. Record scaled field f = 1.439965 F/φ² in these units. Mask f ≥ 1 and flag failures of the tunnelling or planar approximations. Check barrier actions against numerical WKB integration between turning points. Equal work functions must give equal predictions in this model.
  - [x] [MV-01.1 and MV-01.2](experiments/mv01.md) · W, Mo, Pt and uniform work-function grids with SN barrier masking.
- [x] **[MV-02 · Absolute current density](experiments/mv02.md).** Compute log J for both laws and log₁₀(J_MG/J_FN) before exponentiating. Refine every crossing of 1%, 5%, 10% and 50% absolute relative error against MG. Distinguish no acceptable interval from unresolved or negligible current. Record the chosen current floor.
- [x] **[MV-03 · FN plots](experiments/mv03.md).** Differentiate ln(J/F²) with respect to 1/F and fit identical finite windows. Recover the analytic FN slope −bφ^(3/2), check step and window sensitivity, and map slope error and curvature separately. Test whether scaling by f collapses the material curves. Implemented sampled-field and scaled-field maps, local derivatives and finite-window fits; exact threshold refinement is optional follow-up. A slope pass never qualifies absolute current.
- [ ] **MV-04 · Geometry.** Apply both laws to the same converged Laplace field on plates, a spherical cap, a rounded cone, a gated Spindt cell and finally arrays. Compare surface profiles, cap and cone contributions and total I = ∫ J dA. Recover I = JA on uniform plates.
  - [x] [MV-04 comparison](experiments/mv04/README.md) with analytic controls, a rounded cone, an ideal annular gate and a circular array-cell approximation. Finite 3D arrays remain open.
- [x] **[MV-05 · Emitting area](experiments/mv05/README.md).** Compare I/J_apex and the meridional distances enclosing 50%, 90% and 99% of current from the apex on axisymmetric tips. Refine surface quadrature independently of the field grid. For arrays report per-tip current and peak-normalized area.

### Vacuum space charge and automatic solver selection

**MV-06 · Laplace versus Poisson.** Run the following checks separately for each emission law. Use the same law on both sides of each solver comparison.

Keep the fixed-field comparison above as the control. Follow the [Poisson derivation](docs/theory/electrostatics/poisson.md) and [cold emission workflow](docs/theory/electrostatics/coupling.md). [EV-06](experiments/ev06/README.md) supplies the exact planar branch, prescribed-charge finite-difference and flight-time checks, partial planar validity scan, and the first tip fixed-path calculations. The remaining general validation steps below are not closed by that benchmark. [MV-06A/B](experiments/mv06/README.md) extends the classical map with continuum threshold roots, separate field errors, and a matched-vacuum-voltage rounded-tip FN/MG pilot. Archived EV-06D and EV-07L matched-terminal comparisons are kept separate.

- [x] **Verify planar Poisson controls.** EV-06A recovers Laplace at zero charge and the quadratic prescribed-charge plate solution.
- [ ] **Extend numerical Poisson checks.** Refine cathode mesh and independently check field, potential and integrated charge across target geometries.
- [x] **Verify classical planar transport reference.** EV-06A recovers the Child–Langmuir profile and the planar Forbes branch; Fortran cross-check and high-voltage extension are separate tasks.
- [x] **Planar emission/transport scalar reference.** EV-06A solves the FN and MG branches independently.
- [ ] **Cross-check numerical iteration.** Compare against that scalar root for both laws; reproduce Fortran batch, track residuals and conservation.
- [x] **Map Laplace validity in the EV-06A classical planar scan.** W, Mo, Pt and W_Li; 5–10,000 nm requested, 1–8 V/nm at 0.05 V/nm steps, ≤5 kV: resolved domains and 1/5/10% crossings are archived.
- [x] **Refine classical planar validity boundaries (MV-06A).** Exact critical-gap inversion and independent scalar-root checks for 1/5/10% current and field error; 0.25–8 V/nm, 5–10,000 nm, ≤5 kV. Preserve pass/fail and voltage-truncated intervals, including the low-field 5/10 µm cases.
- [ ] **Extend beyond the classical MV-06A domain.** MV-07A supplies the ideal relativistic planar reference and limiting-law/conservation checks; independent Fortran and physical high-voltage validation remain open. Do not extrapolate the 5 kV map as validated device physics.
- [x] **Rounded-tip stationary transport reference.** EV-06B/D and EV-07G–J implement residence-time deposition, energy checks and self-consistent moving paths (three existing MG/WKB laws).
- [x] **Matched-vacuum rounded-tip pilot (MV-06B).** Same voltage and law, elementary FN and planar MG, 5/80 nm gaps, 4–9 V/nm base-grid nominal first-ring field; record cap/cone current, first-ring field and effective-area proxies, cap-only optical RMS, and combined refinement sensitivity. Requalify selected EV-06D and EV-07L archives separately at fixed terminal voltage.
- [ ] **General rounded-tip validity map (MV-06C).** Refine current/field/optics crossings with independent geometry, mesh, launch, softening, quadrature and bias sweeps, including curved MG and energy-resolved WKB. Resolve intercepted/uncovered flux and demonstrate numerical error bounds before recommending the shortcut.
- [ ] **Extend to a gated Mo Spindt cell and arrays.** Vary gate bias, aperture and pitch. Separate geometric screening from beam overlap by pairing charged and empty gaps at identical voltages. Balance emitted, intercepted and collected currents.
- [ ] **Test thermal feedback.** Compare cold, prescribed-temperature and coupled heating runs with vacuum charge off and on. Record peak temperature and current at matched bias.

### Joint validity maps and model selection

[Audit and archived planar cancellation screen](experiments/mv-audit/README.md): 4,276 matched EV-06A samples, zero passes at 20%; do not rerun this grid. [MV-07A/B](experiments/mv07/README.md) extends the mathematical planar domain with a relativistic first integral and independently checked roots; the ideal high-voltage extension is not a validated device operating domain. Keep historical four-model comparisons separate from the curved/energy-resolved hierarchy.

- [ ] **MV-07 · Interaction of both effects.** At each matched geometry, gap and bias run Laplace + FN, Laplace + MG, Poisson + FN and Poisson + MG. Recompute the charge self-consistently for each Poisson run. For each law evaluate |I_L − I_P|/|I_P|. Mark cases where FN passes the vacuum tolerance but MG fails. Quantify interaction by ln(I_P,MG/I_P,FN) − ln(I_L,MG/I_L,FN) for positive resolved currents. Check that it vanishes in the zero-charge limit.
  - [x] **MV-07A.0 · Screen archived planar samples.** [Results](experiments/mv-audit/planar-screen.csv) show no 1–20% coincidence on the resolved EV-06A grid.
  - [x] **MV-07A · Locate planar coincidences in the stated reference models.** No roots in the MV-06 classical domain; 15 matched fixed-gap roots in a separately qualified ideal relativistic extension (≤1 MV, nominal SN scaled field ≤0.95). Refined bias brackets, extrema, inverse-gap roots, quadrature and conservation checks are archived.
  - [ ] **MV-07A extension · Establish a physically supported domain.** Test finite geometries, practical field/voltage limits, independently validated transport (including Fortran) and suitable barrier/supply models. Do not treat ideal high-voltage planar roots as measured or practical operating points.
  - [x] **MV-07B · Measure planar interval widths in the examined domains.** For ε = 1%, 5%, 10% and 20%, refine both boundaries of every detected interval satisfying |expm1(G)| ≤ ε. Report bias limits, width, upper/lower truncation and verify consistency under two bias grids. Extend this to new geometries after physical validation.
  - [x] **MV-07C · Planar stability in the examined domain.** [MV-07C/D](experiments/mv07cd/README.md) tests ±1% bias and gap and ±0.05 eV work function about all 15 ideal planar roots, re-solves shifted matches and explicitly records loss/truncation of a root. No refit of the emission parameters.
  - [x] **MV-07D · Planar diagnostic comparison.** Record both signed log paths and numerically resolved cancellation flags; reconstruct potentials, fields, integrated/per-cell charge and flight times for every root; verify differential conductance with independent step and quadrature refinements. Equal currents do not imply equal slopes, fields or charge.
  - [x] **MV-07D · Rounded-tip fixed-vacuum pilot.** Pair FN/MG with independently moving Poisson charge at the same voltage, for the 4 nm radius and 5/80 nm gaps; extend nominal first-ring fields to 13 V/nm. Archive emitted current, first-ring field, area and spot proxies. The selected high-field mesh-64 MG repeat was interrupted and remains unresolved; previous mesh-64 controls are retained. This is a finite base-grid screen, not proof for arbitrary geometry.
  - [ ] **MV-07C/D extension · Finite geometry and physical robustness.** Complete the high-field mesh-64 MG check, vary radius, height, work function, bias, launch and softening independently, refine any actual matches; use validated curved/energy-resolved transport references, intercepted/collected flux and, with a consistent model, temperature. Map profiles and optical observables before enabling automatic selection. MV-09 must reject a shortcut if either approximation individually fails or remains unresolved.
- [ ] **MV-08 · Validity maps.** Retain direct comparisons with converged Poisson + planar MG at fixed bias within the planar domain. Where curvature matters, additionally compare against converged Poisson + curved MG and energy-resolved WKB/Kemble, separately qualifying semiclassical accuracy. Export numerical/launch uncertainty and optical criteria alongside current, slope, field and area. Map local J and slope against (F, φ), then total current, apex field and area against (bias, gap) by material and geometry. Export all four predictions, signed deviations, numerical uncertainties, validity flags and crossing intervals. Flag cancellation between errors. Require each approximation and the combined result to pass before recommending a simpler model.
  - [x] **MV-08A · Evidence-qualified atlas.** [Results](experiments/mv08/README.md): 800 local field/work-function points with logarithmic and differential slopes; 9,072 archived fixed-bias four-model samples, 15 ideal root diagnostics, 64 new classical six-model controls, and separated finite-geometry/archive comparisons. Carry source hashes, signed path errors, empirical refinement sensitivities, unavailable metrics, independently refined current crossings, cancellation flags and observable-specific screens. No production shortcut is approved.
  - [ ] **MV-08B · Complete reference coverage and numerical qualification.** [Pilot and qualification results](experiments/mv08b/README.md) are available; complete the remaining domains before automatic selection.
    - [x] **MV-08B.1 · Matched fixed-vacuum curved/ER reference pilot.** All eight model combinations at 5/80 nm, nominal 6/8 V/nm, plus 80 nm / 13 V/nm base-grid; 69/69 pilot and 24/24 selected qualification runs resolved. Retain all original FN/MG runs, same-bias slopes, collected cap flux, area/field and radial optical proxies, one-control and three-level transition screens. High-field N=64 four-law attempts timed out and remain explicitly missing.
    - [x] **MV-08B.2 · Optical and high-field qualification for the W pilot.** [Adaptive launch results](experiments/mv08b2/README.md) at 5 and 80 nm include independent mesh and launch-count studies, one-ray-per-ring controls, launch offset and softening, all four legacy N=64 high-field repeats and direct fixed-bias 5% current crossings for energy-resolved emission. The high-field first-ring sensitivity still exceeds 1% for three laws.
    - [x] **MV-08B.3 · Independent high-field controls for the W pilot.** [High-field study](experiments/mv08b3/README.md) at 80 nm and 79.28545 V. Compare legacy and adaptive launch at matched settings, isolate mesh, trajectory count, residence quadrature, launch offset, softening and solver tolerances. Retain the combined repeat separately.
    - [x] **MV-08B.4 · Joint refinement and independent references for the selected cases.** [Results](experiments/mv08b4/README.md) include a fixed-control N × G comparison, three tip gaps, four uniform work functions, planar slopes and 5% crossings, independent Fortran planar transport and cap current checks.
    - [x] **MV-08B.5 · Geometry and independent numerical checks.** [Results](experiments/mv08b5/README.md) cover 13 W tip shapes at a 20 nm gap, four emission laws with and without moving charge, held-out current predictions, local barrier checks, alternative trajectory integration and direct ER 5% radius crossings.
    - [x] **MV-08B.6 · Transfer of the 5% current criterion.** [Results](experiments/mv08b6/README.md) compare a frozen B.5 radius interpolation with a single charge update on 112 new law-condition pairs. Include material, gap and bias changes, false acceptances, joint refinement and charge softening.
    - [ ] **Before general model selection.** Establish numerical margins near transitions, seek independent electrostatic and transport references, and extend the MV-09A runtime study to additional geometries. Keep untested regimes and observables out of automatic selection.
- [ ] **MV-09 · Automatic selection.** Allow independent forced or automatic choices for the barrier and vacuum solver. Default to MG for absolute metal current and start with a configurable 5% current tolerance. Use observable-specific bounds including numerical uncertainty. Fall back to the appropriate converged Poisson + validated emission law for unvalidated shortcuts within its domain (planar MG is not a universal reference; use curved/energy-resolved models where justified). Return an explicit unsupported or unconverged status elsewhere. Compare decisions with the reference on withheld materials, biases and geometries. Report false acceptances, runtime and reasons for fallback. Enable each geometry only after validation.
  - [x] **MV-09A · Vacuum solver for total current at fixed emission law.** [Results](experiments/mv09a/README.md) include forced modes, a guarded single-update probe, replay of B.6 and rotating-order timings with full fallback cost. Shortcuts are restricted to the listed cases.
  - [x] **MV-09B · Emission law for total current at fixed solver.** [Results](experiments/mv09b/README.md) compare four forced laws, an apex-ring supply estimate and automatic selection. Keep the energy-resolved reference at 5% on the tested domain. Allow curved MG at looser budgets on qualified inputs.
  - [x] **MV-09C · Joint choice for total current.** [Results](experiments/mv09c/README.md) include multiplicative error accounting, 87 live selections, eight matched branches, voltage derivatives, surface density profiles and beam radii. Separate a low-current FN/ER crossing from cancellation of large errors.
  - [x] **MV-09D · Independent qualification pilot.** [Results](experiments/mv09d/README.md) cover 12 withheld inputs, four transition controls, costs and separate tests of current, conductance and spot RMS. A switched voltage sweep can give negative differential conductance. Keep the existing eligibility lists.
  - [x] **MV-09E · Selection for a voltage interval.** [Six sampled intervals](experiments/mv09e/README.md) compare pointwise and interval choices with separate current, conductance and spot criteria. Keep one pair throughout the sweep. Offline qualification requires matched references on two meshes.
  - [x] **MV-09F · Cost of interval qualification.** [Six intervals and eight sampling plans](experiments/mv09f/README.md) include disjoint midpoint stencils, sensitivity to conductance limits and measured current-only replay costs. The center plus upper endpoint uses 14 instead of 18 reference solves. Keep sparse choices experimental.
  - [x] **MV-09G · Transfer of sparse qualification.** [Four new intervals](experiments/mv09g/README.md) compare the frozen two-center rule with a third mesh and tighter integration. Default choices match the dense study. Four conductance-budget tests miss low-end margins. Keep general eligibility unchanged.
  - [x] **[MV-09H · Validate endpoint selection](experiments/mv09h/README.md).** Both endpoints matched all 228 dense decisions on four fresh intervals, including 10 unresolved cases. Small interior peaks remain. Keep this rule experimental outside the audited grid.

For semiconductors repeat MV-06 through MV-09 with a validated semiconductor emission law and the internal charge controls below. Keep internal Poisson and carrier transport active in production runs. Only the vacuum solver may use the metal study’s Laplace shortcut after separate validation.

## 5. Spindt field emitter arrays

### Separate gate and dielectric effects in one Mo cell

- [ ] Compare three axisymmetric cross sections at fixed tip geometry, work function, anode gap and anode voltage.

| Case | Geometry | Comparison |
|---|---|---|
| A | Tip and anode in vacuum | Reference field and current |
| B | Add a gate with a circular aperture and vacuum beneath it | B versus A isolates the gate |
| C | Add SiO₂ beneath the gate, leaving a vacuum cavity around the tip | C versus B isolates dielectric polarization before charging |

- [ ] Sweep the same gate voltages in B and C. Plot field lines, surface current density and electron trajectories. Check continuity of potential and normal electric displacement at the uncharged interface in C.
- [ ] Track emitted, gate, wall and anode currents separately. Compare the measured quantity in the [gated Mo experiment](experiments/molybdenum-gated.md) with its simulated counterpart. Record geometry and bias uncertainties.

### Surface charging and vacuum flashover

- [ ] Start C with zero surface charge. Update wall charge from electron impacts and leakage, then solve the field again. For n pointing into vacuum, enforce n·(D_vac − D_oxide) = σ. Check charge balance, time-step convergence and recovery of C with charging disabled. If no electrons hit the wall, test relaxation of an imposed charge.
- [ ] Compare SiO₂, Si₃N₄, Al₂O₃, AlN and HfO₂. Vary permittivity first, then conductivity, trap properties and thermal conductivity. Document surface preparation, temperature, sources and parameter uncertainty.
- [ ] Compare a conventional cone and a post-supported cone. Track tangential wall fields and fields at fixed physical distances from the cathode triple junction. Test sensitivity to edge rounding.
- [ ] Add energy- and angle-dependent secondary electron yield. Compare decay and multiplication after identical seed pulses. Recover the no-secondary case at zero yield.
- [ ] Introduce desorption, gas ionization and space charge in stages. Distinguish avalanche onset from a conducting discharge. Report risk indicators until flashover voltage and delay have been validated against comparable measurements.

### Screening, thermal coupling and manufacturing variation

- [ ] Use a 3D periodic square cell. Sweep pitch p at fixed tip and aperture dimensions. Compare gated and ungated screening against their isolated limits. Plot apex field, emitted current per tip and collected anode current per area versus p/h.
- [ ] Compare isothermal tips, independently heated tips and a shared substrate. Measure the temperature response of neighboring tips when the central current changes.
- [ ] Replace one 20 nm apex with an 18 nm apex. Then sample radii, heights and aperture sizes. Report peak temperature, largest single-tip current fraction and the distribution of collected current.
- [ ] Compare the pitch maximizing collected current density with the optimum subject to thermal stability, wall charging and validated breakdown constraints. State the operating duration and justify each limit.

## 6. Semiconductors and Nanotubes

### Historical experiment — chemically etched p-SiC and n-GaAs

- [ ] Reconstruct the original pair of emitters. The confirmed inputs are p-type SiC, n-type GaAs and chemical etching. The etchant, SiC polytype, crystal faces, dopant densities, illumination and measured current behavior remain unknown. Keep the 6H-SiC benchmark separate from the historical sample until its polytype is confirmed.
- [ ] If the thesis or lab records become available, cite pages and figures for preparation, cleaning, contacts, geometry, gap, vacuum, temperature and bias history. Digitize available I–V curves and micrographs with calibration uncertainties. Label each input as measured, sourced, fitted or assumed. Until then, publish sensitivity ranges and simulated predictions only.
- [ ] Run the historical pair first at matched geometry and bias, then with the measured geometry of each sample when available. Compare onset at a common stated current, I–V curves, emission maps and any observed saturation. Reserve an independent curve or bias interval for validation. Report which observations cannot be reproduced.

### Electron supply, illumination and surface states

- [ ] Start with 6H-SiC. Describe band bending, doping, state occupancy, and electron supply to the surface. Add electrostatics within the material and validate the planar case before modeling a tip.
- [ ] Add GaAs and cross material with conductivity type. Compare p-SiC with n-SiC and p-GaAs with n-GaAs at matched net ionized dopant density, orientation within each material, geometry and temperature. Compare materials at fixed conductivity type. The historical pair alone changes both factors.
- [ ] Sweep donor or acceptor density separately. Couple Poisson's equation to electron and hole continuity with drift, diffusion, generation, recombination and an emitting boundary. Check equilibrium band profiles, charge conservation and balance between contact and emitted currents. Track quasi-Fermi levels, depletion width and possible surface inversion.
- [ ] Test for electron supply limitation, especially in p-SiC. Compare a barrier-only calculation with self-consistent transport. Vary minority-carrier lifetime, contact resistance and generation independently. Check whether a plateau persists and distinguish it from voltage loss or vacuum space charge.
- [ ] Compare darkness with controlled illumination. Sweep photon energy across each absorption edge and photon flux at fixed lattice temperature. Record the change in current, surface electron density and saturation onset. Switch the light off to probe recombination and trap release.
- [ ] Sweep temperature in the dark and under fixed illumination. Separate dopant ionization, carrier generation and transport from thermal changes in barrier transmission. Compare at fixed local field as well as fixed voltage.
- [ ] Compare a clean surface with controlled trap densities, oxide thicknesses, surface dipoles and recombination velocities. Add steps and dislocations separately, then combine with the [etched profiles](#10-tip-fabrication-and-etching). Compare passivated and untreated surfaces at identical geometry before changing the shape.

### Separate charge in the semiconductor from charge in the gap

- [ ] For p-SiC and n-GaAs, run the [four controlled cases](docs/theory/electrostatics/coupling.md#semiconductor-cathodes) at matched contact bias, geometry and surface chemistry. Vary doping, illumination and gap independently. Repeat a gap sweep at fixed nominal vacuum field to isolate transit effects.
- [ ] Track surface band bending, quasi-Fermi levels, carrier flux, vacuum field and collected current. Test whether a plateau shifts with carrier generation or with gap length. Quantify interaction between the two charge regions and check contact-to-collector current balance.
- [ ] Validate automatic vacuum selection against the fully coupled solution. Keep semiconductor Poisson and transport active in both production modes.

### Carbon nanotubes

- [ ] For carbon nanotubes, describe the geometry, electron supply, one-dimensional density of states, and the influence of chirality. Compare with the metal model under the same macroscopic conditions.

## 7. Virtual microscopy and image interpretation

Begin after validating metal field emission, including Murphy–Good theory, and completing the semiconductor and carbon nanotube benchmarks. Start with a tungsten tip of known shape and orientation. For each image, ask which surface features explain the contrast and which measurements could distinguish competing explanations.

### Field emission microscopy (FEM) and field ion microscopy (FIM)

- [ ] Trace electrons from a spherical emitter through the computed vacuum field. Start with radial trajectories in concentric spheres. Check energy conservation and convergence of impact positions before varying launch energy and angle.
- [ ] Build a virtual FEM screen. Weight trajectories by emitted current per surface element. Check that collected and lost currents sum to the emitted current. Compare the surface current map with the screen image before and after detector blur.
- [ ] Map W (100), (110), (111), (211) and (310) poles onto a smooth apex. Vary orientation-dependent work function alone, then facet geometry alone, then both. Compare symmetry, angular separation and brightness across a voltage sweep.
- [ ] Introduce a single adsorbate, an adsorbate island, a step, a surface dislocation, a protrusion and an oxide patch one at a time. Compare each with a clean tip. Track changes in local field, current density and projected spot position.
- [ ] For FIM, reverse the tip polarity and model imaging-gas ionization and ion trajectories separately. Compare projected terrace rings and pole locations with the known atomic geometry before introducing a missing surface atom.

### Atomic force microscopy (AFM) and electrical modes

- [ ] Scan a step, ridge and trench with spherical and conical probes. Check the apparent width of a 10 nm wide, 5 nm high ridge against the geometric prediction of 36.46 nm for a 20 nm spherical radius.
- [ ] Estimate probe shape from synthetic scans by blind tip reconstruction. Test on a separate calibration surface and mark regions the probe could not reach.
- [ ] Compute force–distance curves from sphere–plane van der Waals attraction, then add short-range repulsion and contact mechanics. Vary cantilever stiffness and locate the jump to contact during approach.
- [ ] For electrostatic force microscopy (EFM), compare Maxwell stress integration with the capacitance derivative at fixed voltage. Sweep gap and bias, check mesh convergence and recover the parallel-plate limit.
- [ ] Drive a damped cantilever above a flat sample. Recover the free resonance far from the surface. Measure amplitude, phase, frequency shift and hysteresis on approach and retraction.
- [ ] Simulate contact, tapping and noncontact scans over the same step. Vary scan speed and feedback gain. Compare forward and reverse profiles with the known height and the purely geometric scan.
- [ ] For Kelvin probe force microscopy (KPFM), null the first harmonic of the electrostatic force over two work-function domains. Vary lift height, probe radius and domain width. Measure boundary broadening and contrast loss.

### Scanning tunneling microscopy (STM)

- [ ] Check the slope of log current versus gap for a rectangular barrier. Introduce a trapezoidal barrier and compare constant-height and constant-current images. Use the Tersoff–Hamann approximation at low bias to isolate contrast from the local density of states.
- [ ] Sweep gap and bias between two electrodes. Track barrier turning points, transmission and current through the crossover from direct tunneling to field emission. Check the low-bias and wide-gap limits against the corresponding reference models.

### Scanning electron microscopy (SEM)

- [ ] Use the validated emission model as the electron source. First test the sample response with a prescribed beam, then include the source energy and angular distributions. Compare beam footprints.
- [ ] Simulate elastic scattering and energy loss by Monte Carlo transport. Score secondary and backscattered electrons separately. Vary beam energy, sample tilt and detector position, then introduce dielectric charging. Report sampling uncertainty.

### Inverse problems and the Microscopy Interpretation Guide

- [ ] Fit synthetic FEM data for apex radius, local field enhancement and work-function variation. Compare a single image with a voltage series, temperature series and measured total current. Report indistinguishable parameter sets and test predictions at a withheld bias.
- [ ] Study the same modeled tungsten apex as an emitter in FEM and as a specimen in SEM, AFM, STM and KPFM. Register images to common surface landmarks and document inaccessible regions for each probe.
- [ ] Build a reproducible atlas. Pair the true geometry, facet labels, work function, field and current or force maps with ideal and noisy images, reconstructions and error maps. For each feature, explain alternative causes and propose a measurement that can separate them.

## 8. Crystal defects and emission

For each material, pair a defective tip with a clean control at the same macroscopic geometry, orientation, bias and base temperature. Compare local field and emission maps, I–V curves and current ratios. Vary surface relief, electronic structure and strain separately before combining them.

### Metals — W, then Mo and Pt

- [ ] Compare clean facets with edge and screw dislocations. Move the surface intersection from the apex to the flank in 3D.
- [ ] Test a surface step at fixed work function, a local work-function map on a smooth surface and both together. Avoid counting the surface dipole twice. Check screening against atomistic potential profiles.
- [ ] Sweep strain and thermal cycling. Track local work function, resistance, stress and temperature. Assess irreversible shape changes only with material and size dependent mechanical data.

### Silicon defect benchmark

- [ ] Compare Si(100), Si(110) and Si(111) with controlled surface termination. Sweep n- and p-type doping. Couple Poisson and carrier transport equations and compare band bending, carrier supply and emission before and after passivation.
- [ ] Begin with an axial line charge of finite core radius. Vary sign and magnitude and recover the clean limit at zero charge with other defect effects disabled. Check sensitivity to core radius.
- [ ] Reproduce the axial result in 3D, then move the line off axis. Determine when its current change falls below numerical uncertainty.
- [ ] Compare edge and screw dislocation strain fields and band shifts from deformation potentials. Separate strain from core charge.
- [ ] Add trapping, release and trap-assisted tunneling. Distinguish carrier transport to the surface from escape into vacuum. Compare temperature dependence and emitted electron energy spectra.

### Material data and atomistic calculations

- [ ] Test vacancies, interstitials, impurities, surface defects and oxide inclusions one at a time in both material families. Sweep depth and lateral position. Compare grain boundaries with single-crystal controls for both orientations.
- [ ] Converge DFT slab and supercell sizes. Extract facet work functions, local vacuum-level shifts for metals and defect charge-transition levels for Si. Export parameters to Fortran with units, energy references, provenance and uncertainty.
- [ ] Benchmark VQE on H₂ against exact diagonalization, then repeat for a small active space containing a localized defect state. Propagate energy-difference errors to the current. Retain DFT or measured inputs until the mapping is validated.

## 9. Defects in Spindt arrays

- [ ] Place a dislocation in the central tip of a group of Mo cells in case C. Compare clean, axial and offset configurations. Increase the group size until the nearest-neighbor response converges. Repeat for W, Pt and Si after validating each material model.
- [ ] Switch wall charging and shared-substrate heating on separately and together. Track changes in neighboring fields, temperatures, current partition and wall charge. Verify charge balance including secondaries and leakage.
- [ ] For independent straight dislocations, test the sampler against P(at least one intersection) = 1 − exp(−D_l A), using projected area A and intersection density D_l. Test a 20 nm radius over 10⁶–10¹⁰ cm⁻², then use measured densities and examine clustering.
- [ ] Compare ideal arrays, geometry variation alone, defects alone and both together. Reuse random samples across thermal models. Check convergence of current and temperature distributions and instability rates. Report defect incidence separately from failure probability given a defect.

## 10. Tip fabrication and etching

How much of the change in emission after preparation comes from the apex shape, and how much comes from the electronic state of the surface?

### Literature and material-specific controls

The examples below are independent benchmarks. None identifies the original etchant used for p-SiC or n-GaAs.

- [ ] Build a source table for each material, face and process. Record etchant composition, temperature, bias, illumination, agitation, exposure, cleaning, measured rates, microscopy and chemical evidence. Distinguish observed products from proposed intermediates. Flag missing parameters and conflicting reports.
- [ ] **SiC.** Reproduce orientation and defect effects in [molten KOH etch pits](https://doi.org/10.1149/1.1393930). Separately test carrier selectivity against [photoelectrochemical SiC undercutting](https://www.sciencedirect.com/science/article/pii/S0167577X10008967). Check polytype, polarity and doping before transferring data to p-SiC. Neither benchmark establishes a tip profile.
- [ ] **GaAs.** Compare [phosphoric acid and hydrogen peroxide](https://doi.org/10.1166/jnn.2012.4557) with [citric acid and hydrogen peroxide](https://doi.org/10.1149/1.2069311). Check planar rates and directional profiles where available. Test facet formation, undercut and residual films on n-GaAs. Require tip-specific measurements before claiming a sharpening method.
- [ ] **Tungsten.** Compare static and [dynamic drop-off etching](https://www.jstage.jst.go.jp/article/ejssnt/5/0/5_0_94/_article). Start with a [KOH electrolyte](https://www.nanoqam.ca/help/Multimode/Content/Electrochemistry/Based%20on%20004-1016/STMTipPreparation.htm). Track meniscus position, current distribution, neck thinning, separation and subsequent blunting.
- [ ] **Pt–Ir.** Compare [mechanical cutting and electrochemical sharpening](https://mediatum.ub.tum.de/doc/1311564/442480.pdf#page=45), including the reported calcium chloride finishing step. Use measured profiles for the cut control. Keep alloy properties distinct from pure platinum.

### From surface reactions to emission

- [ ] Start with a measured normal recession rate for a flat surface. Recover linear depth versus time at constant rate. Add orientation-dependent rates and advance a moving boundary. Check spatial and time-step convergence, volume loss and sensitivity to the initial shape.
- [ ] Compare candidate mechanisms for oxidation, dissolution, transport through a surface film and passivation. Enforce elemental and charge balance. Use thermodynamics to screen hypotheses and independent rate or surface-composition data to discriminate between them. Retain multiple mechanisms if the evidence cannot resolve them.
- [ ] Couple surface fluxes to diffusion and flow. For electrochemical cases include electrolyte potential, ion migration and current efficiency. For semiconductors test carrier availability and illumination. Vary agitation and bias separately to distinguish transport limitations from interface kinetics.
- [ ] Fit rates on one set of conditions and predict held-out profiles. Compare apex radius, cone angle, roughness, facet area, preparation time and variability across specimens. Report yields only for a stated acceptance threshold and sample size.
- [ ] Transfer each shape to the electrostatic solver. Compare shape alone, surface chemistry alone and both together against a common control. Use cold MG for metals and the validated semiconductor supply model for SiC and GaAs. Report apex field, I–V curves, effective area and uncertainty. Feed predicted maps into the virtual microscopy experiments.
