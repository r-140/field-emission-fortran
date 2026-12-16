# Field Emission from a Metal Tip

This project aims to reproducibly compare how tip geometry affects the local electric field and emission current. The [project brief](https://chatgpt.com/library?file_id=libfile_e4eac91618708191bd3ef96ec6240d7e&account_id=personal) describes the original problem.

The first release will model an axisymmetric metal tip with a rounded apex facing a planar anode. The inputs are the tip height, apex radius, cone half-angle, tip-to-anode gap, applied voltage, and work function. The model assumes a uniform work function, an equipotential metal surface, and negligible space charge in the vacuum.

The Fortran solver will construct the tip profile and solve Laplace's equation in the vacuum. From that solution it will compute the electric field, the local emission current density, and the total current from the protruding emitter surface. Python will run the solver as a separate process and display the results using Tkinter and Matplotlib. The CLI will also support batch experiments.

Open the [VS Code task guide](docs/vscode.md) for builds, tests and plot previews.

See the [experiment index](experiments/README.md) for the goal and GNU Fortran commands for each runnable case.
Compare [normal derivatives and cap current convergence](experiments/cap-convergence/README.md) on the same Laplace solution.

## Project Documents

| File | Contents |
| --- | --- |
| [ROADMAP.md](ROADMAP.md) | Milestones, tasks, and acceptance criteria |
| [docs/architecture.md](docs/architecture.md) | Repository layout, boundary-value problem, and data contract |
| [docs/developer-guide.md](docs/developer-guide.md) | CLI flow, Fowler–Nordheim implementation, and a worked example |
| [docs/theory.md](docs/theory.md) | The Schrödinger equation, models of metals, derivation of the Fowler–Nordheim exponent, and references |

## Planar Emitter Example

The Fortran 2008 CLI evaluates the elementary Fowler–Nordheim equation at a specified extracting field in V/m and work function in eV. It prints one CSV row with the base-10 logarithm of the current density in A/m². For zero field, the logarithm is negative infinity.

With GNU Fortran and fpm installed, run:

```bash
fpm run --flag "-std=f2008" -- 3.0e9 4.5
```

With GNU Fortran alone:

```bash
mkdir -p build
gfortran -std=f2008 -Wall -Wextra -J build src/emission.f90 app/main.f90 -o build/field-emission-fortran
./build/field-emission-fortran 3.0e9 4.5
```

For these inputs, the expected logarithm is approximately `3.04923`. See the [roadmap](ROADMAP.md) for the next steps toward modeling a rounded tip.

### Plot the Planar Model

From the repository root, build `build/field-emission-fortran` using the GNU Fortran command above. Create the Python environment once:

```bash
python3 -m venv .venv
```

Activate it in each new terminal, install the plotting dependencies, and run the script:

```bash
source .venv/bin/activate
python -m pip install -r requirements.txt
python viz/plot_planar.py ./build/field-emission-fortran
```

The script saves the three plots to `build/planar-emission.png`. On Ubuntu, if creating the environment fails because `ensurepip` is unavailable, install `python3-venv` and retry.

### Verify the Planar Model

The test sweeps 1–5 GV/m at a fixed work function of 4.5 eV. It checks that current density increases with field, the slope between each pair of adjacent Fowler–Nordheim points agrees with the analytical slope, and the 3 GV/m result matches the reference value above.

With fpm:

```bash
fpm test --flag "-std=f2008"
```

The [plate suite](test/test_parallel_plates.f90) uses [test-drive v0.5.0](https://github.com/fortran-lang/test-drive/tree/fd66b4bca683c5fa5d92536075734f0792824d37). Its source and MIT license are in test/support for offline builds. Run `fpm test test_parallel_plates` for signed gradients and scaling or `fpm test test_tip_grid` for 50, 100 and 200 nm apex clearances. The tip enhancement uses the full base-to-anode distance. The decreasing apex field is a regression check for this geometry.


With GNU Fortran alone:

```bash
mkdir -p build
gfortran -std=f2008 -Wall -Wextra -J build src/emission.f90 test/test_planar_emitter.f90 -o build/test_planar_emitter
./build/test_planar_emitter
```
