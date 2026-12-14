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
| Surface profile | surface | profile.csv, surface-summary.csv and surface.png |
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

## Debugging Fortran on Ubuntu

Install GNU Fortran and GDB if missing (`sudo apt install gfortran gdb`).
Install the workspace recommendations from [extensions.json](../.vscode/extensions.json).
Microsoft C/C++ supplies the cppdbg adapter for GDB. Modern Fortran supplies
Fortran editing support. If the editor does not let you set breakpoints in
.f90 files, enable **Debug: Allow Breakpoints Everywhere** in VS Code settings.

Open **Run and Debug** and select a [launch configuration](../.vscode/launch.json).
F5 first runs **Emission: Build debug targets**. It compiles the CLI, examples
and tests with symbols, runtime checks, backtraces and optimization disabled
in build/debug. To build manually use `bash scripts/experiment.sh debug`.
Ctrl+Shift+B still builds optimized programs in build/bin. F5 runs a Fortran
program directly, so experiment CSV goes to the terminal without plotting.
Set a breakpoint before launching. The program runs to completion otherwise.

### First session: verify that voltage doubles the field

1. Open [run_grid](../src/tip_grid.f90#L103) and press F9 on the line
   `field = (-3 * potential(0,apex) ...` before the derivative is evaluated.
2. Select **Fortran: Choose a test**, press F5 and choose **test_tip_grid**.
   The [test](../test/test_tip_grid.f90) uses a small mesh for fast stepping.
3. In Watch inspect `apex`, `step`, `voltage`, `potential(0,apex+1)`.
   In the Debug Console try the GDB commands below with the run_grid frame selected.

```text
-exec print apex
-exec print step
-exec print potential(0,apex:apex+2)
-exec print potential(0:2,apex:apex+2)
```

The first subscript is radial and the second axial. Both start at zero.
At 25 V expect apex = 12, step = 12.5 nm and axial samples of about
0, 5.75513 and 9.88740 V. F10 executes the derivative. Then inspect
`field` (about 5.25325e8 V/m). F5 continues to the 50 V case.
Step over the assignment again to see about 1.05065e9 V/m.
A breakpoint pauses **before** its line, so field can be undefined on arrival.

### Where to stop next

| Launch | Location | Watch after stepping |
| --- | --- | --- |
| Tip field (intersections) | [Interior update](../src/laplace.f90#L99) | i, j, sweep, potential(i,j) |
| Cap convergence | [Curvature correction](../src/normal_field.f90#L94) | d, p, g, field |
| Laplace vs cosine | [Ring contribution](../src/cap_current.f90#L102) | ring, s, r, f, current |

Use a conditional breakpoint such as `ring == 4096` in the ring loop.
Keep Watch expressions small. The launch profiles limit GDB text output to
16 array elements. F11 steps into a call, Shift+F11 steps out, and Shift+F5
stops debugging. These are the default shortcuts. Keymap extensions may override them.

## Modern Fortran diagnostics

Run `bash scripts/experiment.sh modules` from the repository root after checkout
or a compiler change. This refreshes the module interfaces without linking or
replacing any executable. Build, debug and test tasks also refresh them.
After changing workspace settings, reopen the affected source file.

The workspace reads interfaces from build/modules and directs lint output
to build/lint. Avoid recursive include paths under build, which can pick up
older interfaces. If a symbol still appears missing, check for stray .mod
files in the repository root and src, and verify that the linter uses the
same compiler as the build. To check the tip grid directly:

```bash
gfortran -std=f2008 -I build/modules -J build/lint -fsyntax-only src/tip_grid.f90
```
