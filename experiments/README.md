# Field Emission Experiments

Theory · [Stationary states and flux](../docs/theory/foundations/stationary-states.md) · [The elementary Fowler–Nordheim equation](../docs/theory/metals/fowler-nordheim.md) · [From electrode voltage to extracting field](../docs/theory/electrostatics/laplace-equation.md)

Start with the exact field between plates, check the emission law, then add curvature and solve for the field on the metal. The final studies test convergence and locate the emitting region. Use the [report template](TEMPLATE.md) for new experiments.

| Physical question | Experiment | Quantity to inspect |
| --- | --- | --- |
| How does gap affect measured tungsten emission? | [EV-01 · Li et al.](ev01/README.md) | Measured I–V and FN plots |
| Does the field scale inversely with separation? | [Parallel plates](parallel-plates.md) | Field in V/m |
| Can two emission laws agree in slope but differ in density? | [MV-03](mv03.md) | Local and fitted FN slopes |
| Does the barrier give the expected emission law? | [Planar emitter and WKB](planar-emission.md) | Slope and barrier exponent |
| How much does the work function change the current? | [Material sweep](cap-sweep.md) | Cap current at fixed apex field |
| Can radius alone explain two measured slopes? | [Madanat tungsten tips](tungsten-madanat/README.md) | Prediction error on W2 |
| How sensitive is the apex field to the numerical domain? | [Rounded tip](rounded-tip.md) | Field enhancement and mesh change |
| How much does the assumed field profile matter? | [Laplace versus cosine](cap-laplace/README.md) | Two cap currents at matched pole field |
| Does the derivative converge? | [Cap convergence](cap-convergence/README.md) | Current and observed order |
| Where does emission originate? | [Full surface](surface-profile/README.md) | Cone fraction and s99 |
| How does the image barrier change emission? | [Cold MG vs FN](murphy-good/README.md) | Current gain and emission footprint |
| How does geometry change total FN and MG emission? | [MV-04](mv04/README.md) | Matched fields and surface integrals |
| How far from the pole does emission extend? | [MV-05](mv05/README.md) | Effective area and current quantiles |
| When does Laplace cease to approximate Poisson? | [MV-06](mv06/README.md) | Classical planar threshold roots and paired tip pilot |
| Can barrier and space-charge errors compensate? | [MV-07](mv07/README.md) | Four-model roots and tolerance windows; ideal relativistic planar extension |
| Does matched current imply matched physics? | [MV-07C/D](mv07cd/README.md) | Perturbed roots, slopes, field and charge profiles, rounded-tip screen |
| Where do the approximations agree, and what is unresolved? | [MV-08A](mv08/README.md) | Evidence-qualified validity atlas; local slopes, four-model paths, energy-resolved planar controls and separate curved/terminal comparisons |
| How does the curved barrier change moving-charge emission and optics? | [MV-08B](mv08b/README.md) | Eight fixed-vacuum models, independent refinement and voltage derivatives; unresolved high-field repeats retained |
| Does trajectory grouping bias the spot radius? | [MV-08B.2](mv08b2/README.md) | Adaptive quadrature, all-ring controls, four high-field repeats and fixed-voltage 5% current crossings |
| Which high-field controls change the local field and total current? | [MV-08B.3](mv08b3/README.md) | Matched legacy and adaptive trajectories, individual numerical controls and fixed-position cap fields |
| Can separate refinements predict the joint result? | [MV-08B.4](mv08b4/README.md) | Matched mesh and trajectory changes, W/Mo/Pt at three gaps, Fortran cap checks and planar thresholds |
| How does geometry shift the 5% Laplace limit? | [MV-08B.5](mv08b5/README.md) | Matched-field radius and H/R sweeps, held-out shapes, direct crossings, barrier and trajectory checks |
| Does the 5% Laplace criterion transfer across conditions? | [MV-08B.6](mv08b6/README.md) | Radius-only and one-step predictions, false accepts, work function and gap contrasts, sensitivity tests |
| When does automatic vacuum solver selection save time? | [MV-09A](mv09a/README.md) | Forced Laplace and Poisson, current-only selection, archived checks and live timings including fallback |
| Which emission laws meet a specified current tolerance? | [MV-09B](mv09b/README.md) | Matched Laplace and Poisson comparisons, first-ring supply estimate, automatic law selection and timings |
| Can matching currents conceal different slopes or beam radii? | [MV-09C](mv09c/README.md) | Joint choice, signed error paths, Pt crossing, surface density and beam RMS |
| Do joint choices transfer to unseen conditions and voltage sweeps? | [MV-09D](mv09d/README.md) | Guarded and trial decisions, current, differential conductance, beam RMS and switching artifacts |
| Can one pair cover an entire sampled voltage interval? | [MV-09E](mv09e/README.md) | Two meshes, three error budgets, fixed-branch replay and differential conductance near transitions |
| How many reference voltages does interval selection need? | [MV-09F](mv09f/README.md) | Sparse qualification, independent midpoint stencils, missed tolerances and break-even cost |
| Does sparse selection transfer to wider intervals? | [MV-09G](mv09g/README.md) | Four new geometries, charge suppression and nine-center checks against a third mesh |
| Can the interior error exceed both endpoints? | [MV-09H](mv09h/README.md) | Frozen endpoint choices, interleaved derivative stencils, interior peaks and conductance budget thresholds |
| Do uncorrected FN and MG predict the eight measured nanogap traces? | [EV-02](ev02/README.md) | Matched-voltage current errors |
| Can geometry changes account for the EV-02 residuals? | [EV-03](ev03/README.md) | Current ratios at the EV-01 crossings and geometry sensitivity |
| How much does curvature change the tunnelling barrier at the reported radius? | [EV-04](ev04/README.md) | WKB action, supply factor and current ratios |
| When does cold MG cease to approximate the energy-resolved semiclassical current? | [EV-04C](ev04c/README.md) | 1%, 5%, 10% accuracy map, exact smooth-barrier controls and nanogap current |
| Can ordinary voltage losses explain the nanogap discrepancy? | [EV-05](ev05/README.md) | Three-law circuit decorator, required offset/resistance and withheld predictions |
| When does FN reproduce the absolute MG density? | [MV-02](mv02.md) | Relative error above a density floor |

Run the commands from the repository root. The Fortran examples and checks use fpm with GNU Fortran.

Edit [materials](../src/materials.f90) for metal symbols and work functions. Set the two tip geometries, field sweep, anode voltage and mesh parameters in [experiment parameters](../src/experiment_parameters.f90), then recompile. The anode coordinate is measured from the cathode plane. The axial derivative requires two mesh steps above the apex. The cap profile also needs room for a nine-step sampling ray and its interpolation stencil.

Run the independent voltage scaling check with `fpm test test_tip_grid`.

## Parallel-plate reference

[Experiment report](parallel-plates.md)

```bash
bash scripts/experiment.sh plates
```

## Planar emission and numerical checks

[Experiment report](planar-emission.md)

```bash
fpm test
```

To plot the planar barrier, current density, and Fowler–Nordheim curve:

```bash
bash scripts/experiment.sh setup
bash scripts/experiment.sh planar
```

The plot is saved to `build/planar-emission.png`.

## Rounded-cap sweep and tungsten slope comparison

- [Rounded-cap material sweep](cap-sweep.md) — compare integrated currents for W, Mo, and Pt at the same prescribed apex fields and geometry.
- [Tungsten slope comparison from Madanat et al.](tungsten-madanat/README.md) — calibrate radius-only slope scaling on W1 and test it on W2. The same Python analyzer runs this comparison.

With the Python environment above:

```bash
bash scripts/experiment.sh sweep
```

The sweep CSV records 41 apex fields per metal. The analyzer writes `build/experiments/slope-comparison.csv` and `build/experiments/experiment-comparison.png`.

## Rounded-tip electrostatics

[Experiment report](rounded-tip.md)

```bash
bash scripts/experiment.sh staircase
bash scripts/experiment.sh intersections
```

## Surface field and current

[Compare Laplace and cosine fields on a tungsten cap](cap-laplace/README.md).

## Cap current convergence

[Compare derivative strategies](cap-convergence/README.md) on the same potential, check the exact field between spheres and estimate the limiting current.

## Full tip surface

[Where does the current originate?](surface-profile/README.md) Compare the cap and cone, locate the rings supplying 99% of the current and calculate the effective area.

## Tungsten nanogap model validity

- [EV-04A/B](ev04/README.md) — curvature of the tunnelling barrier.
- [EV-04C](ev04c/README.md) — validity of the cold MG tangent approximation.
- [EV-05](ev05/README.md) — contact and Ohmic voltage losses.
- [EV-06](ev06/README.md) — exact planar transport and fixed-path tip space-charge response.
- [EV-06D](ev06d/README.md) — self-consistent re-traced stationary Poisson transport.
- [EV-07](ev07/README.md) — work function, contact ablation and required uniform active fraction.
- [EV-07D](ev07d/README.md) — nonuniform work-function maps and electrostatic patch fields.
- [EV-07E](ev07e/README.md) — width, contrast, location, matched depression area and patch-aware trajectories.
- [EV-07F](ev07f/README.md) — non-axisymmetric Fourier BEM, work-function patches and 3D ballistic anode impact.
- [EV-07G](ev07g/README.md) — stationary 3D Fourier-Poisson, self-consistent moving and fixed paths, beam footprint.
- [EV-07H](ev07h/README.md) — independent 3D resolution and source sensitivities; separate current, charge and footprint acceptance.
- [EV-07I](ev07i/README.md) — flux-weighted and adaptive launch quadrature compared with the midpoint source.
- [EV-07J](ev07j/README.md) — unmerged angular sectors, independent and coupled source refinement, and second-moment leverage of peripheral emission.
- [EV-07K](ev07k/README.md) — positive two-node moment quadrature and footprint-leverage adaptation at equal trajectory budgets.
- [EV-07L](ev07l/README.md) — independent and coupled refinement of the moment quadrature with unmerged azimuthal cells, fixed charge harmonics, and long-gap checks.
- [MV series audit](mv-audit/README.md) — review remaining model-validity tasks and screen the existing EV-06A planar grid for error cancellation.

## Planned benchmarks

- [Tungsten nanogap benchmark](tungsten-nanogap.md) — test the effect of anode proximity against measured currents at different gaps. [EV-01](ev01/README.md) covers the experimental data. [EV-02](ev02/README.md) provides the independent 4 nm calculation; [EV-03](ev03/README.md) probes its geometry sensitivity. Larger measured tip data sets remain open.
- [Gated molybdenum benchmark](molybdenum-gated.md) — compare collected current with gate-voltage measurements. Requires extraction-gate geometry and data import.
