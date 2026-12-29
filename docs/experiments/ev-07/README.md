# EV-07 — Surface physics and identifiability

This series extends existing electrostatics and emission models **without replacing them**. Each new surface effect is opt-in; `baseline` reproduces existing defaults.

| Experiment | Focus | Documentation |
|---|---|---|
| EV-07A | Work function | [EV-07A](ev-07a.md) |
| EV-07B | Crystal orientation | [EV-07B](ev-07b.md) |
| EV-07C | Active area | [EV-07C](ev-07c.md) |
| EV-07D | Identifiability | [EV-07D](ev-07d.md) |

## Model comparison matrix

Keep the historical model names and code paths as implemented in the repository. Compare, where supported: Laplace + FN, Laplace + MG, energy-resolved emission, Poisson with fixed trajectories, and self-consistent Poisson with updated trajectories. An unavailable combination must be marked **not implemented**, not silently approximated.

Run each EV-07 surface configuration with the same geometry, applied voltage, discretization, and convergence criteria as its baseline. Export `model_id`, `surface_model`, `electrostatic_solver`, `emission_law`, `trajectory_mode`, `mesh_id`, and all tolerances.

## Suggested acceptance gates

1. Unmodified baselines reproduce their recorded outputs within established regression tolerances.
2. A constant work-function map matches the uniform-work-function implementation.
3. An all-active mask matches the baseline; an all-inactive mask yields zero emitted current (subject to solver handling).
4. A crystal rotation respecting symmetry produces the same result within numerical error.
5. EV-07D reports parameter correlation, uncertainty, and held-out predictions rather than only training fit.

## Prerequisite

[EV-06D convergence protocol](../ev-06/ev-06d-convergence.md). EV-06D is not declared mesh-converged until its numerical evidence is recorded.
