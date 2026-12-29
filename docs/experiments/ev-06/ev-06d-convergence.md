# EV-06D — Convergence and regression acceptance protocol

## Problem Definition

A small difference in total current between two trajectory schemes does not establish mesh convergence. Confirm independent convergence of electrostatics, trajectories, charge balance, and emission observables before using EV-06D as the reference for EV-07.

## Goal

Quantify discretization error and iterative error independently while retaining every existing baseline model.

## Short Theory

For an observable $Q_h$ evaluated on successive grids, compare relative differences $|Q_h-Q_{h/2}|/\max(|Q_{h/2}|,Q_{\rm floor})$. State the floor and compare fields on a common physical sampling grid. Estimate observed convergence order only when the refinement ratio is consistent and results are in the asymptotic regime.

## Experiment Description

1. Freeze geometry, bias, material, emission law, and boundary conditions. Record source commit and run configuration.
2. Solve on at least three systematically refined spatial grids, with matching physical domains and boundary treatment.
3. On each grid, separately halve trajectory integration step and refine emission launch quadrature.
4. Tighten nonlinear/Poisson iteration tolerances and confirm observable stability.
5. Compare total emitted and collected current, apex normal field, potential field, space-charge density, impact positions, flight-time distribution, and charge continuity.
6. Compare EV-06B and EV-06D under identical inputs; retain both as selectable baselines.

## Implementation

Proposed output columns: `model_id,commit,grid_id,trajectory_step,launch_points,iteration_tolerance,emitted_current_a,collected_current_a,apex_field_v_m,potential_error,charge_error,impact_error,flight_time_error,continuity_error,converged`.

Do not change existing solver defaults. Add a dedicated convergence runner or test configuration only after identifying the current repository entry points.

## Assumptions and compromises

Suggested **provisional** thresholds (to be validated against problem scale): 1% for apex field and potential, 5% for total current, 0.1% for charge continuity. Trajectory distribution metrics require documented physically meaningful absolute and relative tolerances. Iterative residuals and grid differences are different measurements.

## Results

Pending measured three-grid and trajectory-step tables. Earlier regression results, if any, are not a substitute for this evidence.

## Conclusion

Acceptance requires reproducible numerical evidence and a passing baseline regression suite. Until then EV-06D remains *functionally checked, convergence pending*.
