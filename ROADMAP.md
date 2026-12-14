# Roadmap

**Next experiment: [cold Murphy–Good versus elementary Fowler–Nordheim](#next-experiment).**
Keep the tungsten tip and its electrostatic solution fixed. Change only the local emission law.

Status as of 14 December 2026. Checked items describe completed calculations or
implemented features. The full-surface results include the separately tested
`surface-profile.patch`, pending integration on top of `0b52778`.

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

## Next experiment

### Cold Murphy–Good emission from the same tungsten tip

**Question.** How much does image-charge attraction change the predicted current
and the extent of the emitting region when the vacuum field is held fixed?
Start with the zero-temperature, locally planar model described in the
[barrier and current derivation](docs/theory/murphy-good.md) and [Murphy and Good (1956)](https://doi.org/10.1103/PhysRev.102.1464).

1. [ ] **Separate the emission law from the field strategy.** Inject a log-density function into the [ring integrator](src/cap_current.f90). Keep elementary FN as the default. Preserve all ten existing tests and reproduce the FN reference rows.
2. [ ] **Check the barrier in the planar case.** Implement the Schottky–Nordheim barrier, its two turning points and the scaled field. Document units, validity range and handling of zero field and barrier suppression. Plot both barriers at identical field and work function.
3. [ ] **Validate the cold Murphy–Good (MG) law.** Include the barrier factor v in the exponent and the t⁻² prefactor. Compare the barrier exponent with independent numerical WKB integration, check the prefactor against reference values and recover elementary FN when both factors are set to one. Record errors and approximation limits.
4. [ ] **Run the paired surface experiment.** On each of the 32, 48 and 72 grids, solve Laplace once. Evaluate both laws on identical rings using the same normal field and uniform work function. Keep the electrostatic curvature correction fixed. Accumulate cap and cone currents independently.
5. [ ] **Compare and publish.** Plot local log density and cumulative current against arc length. Tabulate pole density, cap, cone and total currents, MG/FN current ratio, effective area and distances supplying 50%, 90% and 99% of current. Use log ratios where currents underflow.
6. [ ] **Check convergence independently for MG.** Report 48-to-72 changes against the 1% and 5% targets. Refine further if either fails. Include the experiment README, source links, reference CSV, plots, tests and VS Code run/debug entries.

The immediate deliverable is a controlled comparison of two emission laws.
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
- [ ] Import the [tungsten nanogap](experiments/tungsten-nanogap.md) data and test how changing the anode gap affects the current.
- [ ] Import the [gated molybdenum](experiments/molybdenum-gated.md) data and run the comparison once the geometry includes the extraction gate.

## 5. Semiconductors and Nanotubes

- [ ] Start with 6H-SiC. Describe band bending, doping, state occupancy, and electron supply to the surface. Add electrostatics within the material and validate the planar case before modeling a tip.
- [ ] For carbon nanotubes, describe the geometry, electron supply, one-dimensional density of states, and the influence of chirality. Compare with the metal model under the same macroscopic conditions.
