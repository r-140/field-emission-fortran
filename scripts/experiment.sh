#!/usr/bin/env bash
# Linux task entry point. Run from any directory with bash scripts/experiment.sh ACTION.
set -euo pipefail
cd "$(dirname "$0")/.."
action=${1:?Missing action}
mkdir -p build
work=$(mktemp -d build/task.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
compiler=${FC:-gfortran}
optimization=(-O3)
if [[ $action == debug ]]; then
    optimization=(-O0 -g3 -gdwarf-4 -fno-omit-frame-pointer -fbacktrace)
fi
flags=("${optimization[@]}" -std=f2008 -Wall -Wextra -fcheck=all -J "$work" -I "$work")
python=python3
if [[ -x .venv/bin/python ]]; then python=.venv/bin/python; fi

compile_modules() {
    local source
    objects=()
    for source in parallel_plates geometry laplace tip_grid experiment_parameters materials emission cap_current normal_field; do
        "$compiler" "${flags[@]}" -c "src/$source.f90" -o "$work/$source.o"
        objects+=("$work/$source.o")
    done

    # Publish only after every module compiled. Keep the linter's own output separate.
    mkdir -p build/modules build/lint
    local mod
    for mod in "$work"/*.mod; do
        cp "$mod" "$work/export.mod"
        mv -f "$work/export.mod" "build/modules/${mod##*/}"
    done
}

link_program() {
    local name=$1 source=$2
    "$compiler" "${flags[@]}" "${objects[@]}" "$source" -o "$work/$name"
}

run_csv() {
    local program=$1 output=$2
    shift 2
    echo "Running $program $*"
    GFORTRAN_UNBUFFERED_ALL=1 "$work/$program" "$@" | tee "$work/output.csv"
    mv "$work/output.csv" "build/$output.csv"
    echo "Saved $PWD/build/$output.csv"
}

preview() {
    local image=$1
    test -s "$image"
    echo "Plot: $PWD/$image"
    if [[ -n ${VSCODE_IPC_HOOK_CLI:-} ]] && command -v code >/dev/null; then
        code --reuse-window "$image" && return 0
    fi
    if [[ -n ${DISPLAY:-}${WAYLAND_DISPLAY:-} ]] && command -v xdg-open >/dev/null; then
        xdg-open "$image" && return 0
    fi
    echo "Open $image in the Explorer."
}

case "$action" in
    setup)
        if [[ ! -x .venv/bin/python ]]; then python3 -m venv .venv; fi
        .venv/bin/python -m pip install -r requirements.txt
        exit ;;
    plot)
        if [[ ! -s build/cap-convergence.csv ]]; then
            echo "Run the convergence experiment first or choose the reference plot." >&2
            exit 1
        fi
        "$python" viz/plot_convergence.py build/cap-convergence.csv
        preview build/convergence.png
        exit ;;
    reference)
        "$python" viz/plot_convergence.py experiments/cap-convergence/reference.csv --output build/reference.png
        preview build/reference.png
        exit ;;
esac

compile_modules
if [[ $action == test || $action == debug ]]; then
    "$compiler" "${flags[@]}" -c test/support/testdrive.F90 -o "$work/testdrive.o"
    objects+=("$work/testdrive.o")
    cp "$work/testdrive.mod" build/modules/
fi
case "$action" in
    modules)
        echo "Updated Fortran interfaces in $PWD/build/modules" ;;
    build|debug)
        destination=build/bin
        if [[ $action == debug ]]; then destination=build/debug; fi
        mkdir -p "$destination"
        link_program field-emission-fortran app/main.f90
        mv "$work/field-emission-fortran" "$destination/"
        for source in example/*.f90; do
            name=$(basename "$source" .f90)
            link_program "$name" "$source"
            mv "$work/$name" "$destination/"
        done
        if [[ $action == debug ]]; then
            for source in test/*.f90; do
                name=$(basename "$source" .f90)
                link_program "$name" "$source"
                mv "$work/$name" "$destination/"
            done
        fi
        echo "Built $action targets in $PWD/$destination" ;;
    test)
        count=0
        for source in test/*.f90; do
            link_program check "$source"
            "$work/check"
            echo "PASS $source"
            ((++count))
        done
        echo "$count tests passed" ;;
    planar)
        link_program planar app/main.f90
        "$python" viz/plot_planar.py "$work/planar"
        preview build/planar-emission.png ;;
    plates)
        link_program plates example/parallel_plates.f90
        "$work/plates" ;;
    sweep)
        link_program cap_sweep example/cap_sweep.f90
        run_csv cap_sweep cap-sweep
        "$python" viz/analyze_experiments.py build/cap-sweep.csv
        preview build/experiments/experiment-comparison.png ;;
    staircase|intersections)
        link_program tip_laplace example/tip_laplace.f90
        run_csv tip_laplace "$action" "$action" ;;
    cap)
        link_program cap_laplace example/cap_laplace.f90
        run_csv cap_laplace cap-laplace ;;
    surface)
        link_program surface_profile example/surface_profile.f90
        echo "Solving 32, 48 and 72 cells per apex radius..."
        "$work/surface_profile" > "$work/profile.csv"
        mv "$work/profile.csv" build/profile.csv
        "$python" viz/plot_surface.py build/profile.csv
        preview build/surface.png ;;
    convergence)
        link_program cap_convergence example/cap_convergence.f90
        run_csv cap_convergence cap-convergence
        "$python" viz/plot_convergence.py build/cap-convergence.csv
        preview build/convergence.png ;;
    *) echo "Unknown action: $action" >&2; exit 2 ;;
esac
