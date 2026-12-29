# EV-06D — executable convergence acceptance

This companion to `ev-06d-convergence.md` is **a post-processing tool**, not a new physics solver. It does not generate synthetic physics data, overwrite existing models, or assert convergence without measurements.

## Run

```bash
python3 scripts/ev06d_convergence.py \
  --input results/ev-06d/convergence.csv \
  --output results/ev-06d/convergence-report.json
```

Exit code `0` means all requested studies and configured metrics pass; exit code `1` means failure or missing studies. The CSV must contain at least three measurements per study and model, ordered by the numeric `level` (a **decreasing** refinement parameter, e.g. mesh spacing `h`, integration step, `1/launch_points`, or iteration tolerance). The tool sorts by level itself.

Required columns:

`study,level,model_id,commit,grid_id,trajectory_step,launch_points,iteration_tolerance,emitted_current_a,collected_current_a,apex_field_v_m`

Optional columns: `potential_error,charge_error,impact_error,flight_time_error,continuity_error`. Optional fields are only checked if explicitly configured in the tolerances JSON. Do not mix physical conditions or boundary conditions within one study. `commit` must identify the solver revision; use one commit per study. Keep geometry, bias, material, and emission law identical across measurements; capture these in separate run metadata.

Example tolerance configuration:

```json
{
  "emitted_current_a": 0.05,
  "collected_current_a": 0.05,
  "apex_field_v_m": 0.01,
  "continuity_error": 0.001
}
```

Run with `--tolerances config.json`. For quantities near zero, specify physically justified absolute normalization scales using `--floors floors.json` (mapping metric names to positive numbers). Otherwise, zero-reference changes fail unless both values are zero. Optional error fields need consistent definitions and units across resolutions.

The four studies are `grid`, `trajectory`, `launch`, `iteration`. For each study, freeze the other three discretization controls. The runner compares the two finest levels against thresholds, records all adjacent comparisons, and requires at least three levels. A pass **does not establish formal convergence order** or guarantee that error is small relative to the continuum solution. Inspect field and trajectory distributions separately; scalar observables can hide spatial errors.

The runner is intentionally independent of Fortran module and executable names because their current interfaces must be verified before wiring automated solver invocation. To complete EV-06D, connect the actual solver output to this CSV contract, add field-distribution norms and charge-continuity diagnostics, and validate three-grid results with real measurements.
