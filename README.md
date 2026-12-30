# Field Emission from a Metal Tip

This project aims to reproducibly compare how tip geometry affects the local electric field and emission current. The [project brief](https://chatgpt.com/library?file_id=libfile_e4eac91618708191bd3ef96ec6240d7e&account_id=personal) describes the original problem.

The first release will model an axisymmetric metal tip with a rounded apex facing a planar anode. The inputs are the tip height, apex radius, cone half-angle, tip-to-anode gap, applied voltage, and work function. The model assumes a uniform work function, an equipotential metal surface, and negligible space charge in the vacuum.

The Fortran solver will construct the tip profile and solve Laplace's equation in the vacuum. From that solution it will compute the electric field, the local emission current density, and the total current from the protruding emitter surface. Python will run the solver as a separate process and display the results using Tkinter and Matplotlib. The CLI will also support batch experiments.

Open the [VS Code task guide](docs/vscode.md) for builds, tests and plot previews.

See the [experiment index](experiments/README.md) for the goal and run commands for each runnable case.
Compare [normal derivatives and cap current convergence](experiments/cap-convergence/README.md) on the same Laplace solution.

## Project Documents

| File | Contents |
| --- | --- |
| [ROADMAP.md](ROADMAP.md) | Milestones, tasks, and acceptance criteria |
| [docs/architecture.md](docs/architecture.md) | Repository layout, boundary-value problem, and data contract |
| [docs/developer-guide.md](docs/developer-guide.md) | CLI flow, Fowler–Nordheim implementation, and a worked example |
| [docs/theory.md](docs/theory.md) | Physics of Electron Emission · 18 chapters from stationary states to gated arrays, with worked examples and numerical checks |

## Planar Emitter Example

The Fortran 2008 CLI evaluates the elementary Fowler–Nordheim equation at a specified extracting field in V/m and work function in eV. It prints one CSV row with the base-10 logarithm of the current density in A/m². For zero field, the logarithm is negative infinity.

Install GNU Fortran and fpm (tested with 0.14.0). On Ubuntu, run `sudo apt install gfortran pipx`, `pipx install fpm` and `pipx ensurepath`, then open a new terminal.

fpm discovers the library, CLI, examples and tests. Run these commands from the repository root:

```bash
fpm build --profile release
fpm run --profile release -- 3.0e9 4.5
```

For these inputs, the expected logarithm is approximately `3.04923`. See the [roadmap](ROADMAP.md) for the next steps toward modeling a rounded tip.

### Plot the Planar Model

From the repository root, set up Python once and run the experiment.

```bash
bash scripts/experiment.sh setup
bash scripts/experiment.sh planar
```

The script saves the three plots to `build/planar-emission.png`. On Ubuntu, if creating the environment fails because `ensurepip` is unavailable, install `python3-venv` and retry.

### Run the Python regression tests

Use `bash scripts/experiment.sh test-python` after setup. This selects
the same interpreter as the experiments, including the project `.venv`
when present. To inspect the archived high-field study, run
`bash scripts/experiment.sh mv08b3`. See [MV-08B.3](experiments/mv08b3/README.md)
for recomputation options.

### Verify the Planar Model

The test sweeps 1–5 GV/m at a fixed work function of 4.5 eV. It checks that current density increases with field, the slope between each pair of adjacent Fowler–Nordheim points agrees with the analytical slope, and the 3 GV/m result matches the reference value above.

With fpm:

```bash
fpm test
fpm test test_planar_emitter
```

The [plate suite](test/test_parallel_plates.f90) uses [test-drive v0.5.0](https://github.com/fortran-lang/test-drive/tree/fd66b4bca683c5fa5d92536075734f0792824d37). Its source and MIT license are in test/support for offline builds. Run `fpm test test_parallel_plates` for signed gradients and scaling or `fpm test test_tip_grid` for 50, 100 and 200 nm apex clearances. The tip enhancement uses the full base-to-anode distance. The decreasing apex field is a regression check for this geometry.
