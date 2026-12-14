# VS Code tasks on Linux

Open the repository root as the workspace. The [tasks](../.vscode/tasks.json)
run [Bash commands](../scripts/experiment.sh) with GNU Fortran and Python 3.
No VS Code extensions or fpm installation are required.

- **Ctrl+Shift+B** builds the CLI and examples with the default VS Code shortcuts.
- **Ctrl+Shift+P** → **Tasks: Run Test Task** runs all Fortran tests.
- **Ctrl+Shift+P** → **Tasks: Run Task** → type **Emission** to choose any task.
  If a keymap remaps these shortcuts, use the Terminal menu or Command Palette.

If Matplotlib is missing, run **Emission: Set up plotting environment** once.
This uses Python's venv module, reuses an existing .venv and installs requirements.txt.
Plots prefer .venv/bin/python and otherwise use python3. No activation is needed.

## Choosing a task

Each task label starts with **Emission:**. To run it in a terminal use
`bash scripts/experiment.sh ACTION` with the action from the table.

| Task | Action | Result under build/ |
| --- | --- | --- |
| Build all | build | bin/ with the CLI and all examples |
| Run all tests | test | Pass count in the terminal |
| Preview reference curves | reference | reference.png from the checked-in convergence CSV |
| Convergence and plot | convergence | cap-convergence.csv and convergence.png |
| Replot convergence | plot | convergence.png from the most recent local CSV |
| Laplace vs cosine | cap | cap-laplace.csv |
| Tip field with staircase boundary | staircase | staircase.csv |
| Tip field with intersections | intersections | intersections.csv |
| Material sweep and Madanat comparison | sweep | cap-sweep.csv and experiments/ with a PNG and slope-comparison.csv |
| Planar emission | planar | planar-emission.png |
| Parallel plates | plates | Field table in the terminal |
| Set up plotting environment | setup | Python packages in the project .venv |

Start with **Preview reference curves** to check the plot viewer without solving.
For a fresh calculation choose **Convergence and plot**. It displays each row as
the solver finishes a mesh. The largest meshes take longer. A failed solver
leaves the previous completed CSV intact. If plotting fails after the solve,
fix the Python environment and choose **Replot convergence**.

Plots open via the VS Code CLI in the current window when available. Otherwise
the script tries the desktop viewer and always prints the PNG path. You can
also open the file in the Explorer. The reference preview has a separate path
so it cannot overwrite a graph from your own run.
