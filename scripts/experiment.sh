#!/usr/bin/env bash
# Linux task entry point. Run from any directory with bash scripts/experiment.sh ACTION.
set -euo pipefail
cd "$(dirname "$0")/.."
action=${1:?Missing action}
mkdir -p build
work=$(mktemp -d build/task.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
python=python3
if [[ -x .venv/bin/python ]]; then python=.venv/bin/python; fi

# Stage only the requested executable. fpm progress must never enter a data stream.
stage() {
    fpm run --profile release --runner "cp -t $work" "$@" >&2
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
    test-python)
        if ! "$python" -c 'import numpy, scipy, matplotlib'; then
            echo "Missing Python dependencies for $python. Run bash scripts/experiment.sh setup" >&2
            exit 1
        fi
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" -m unittest discover -s tests -v ;;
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
    planar)
        stage field-emission-fortran
        "$python" viz/plot_planar.py "$work/field-emission-fortran"
        preview build/planar-emission.png ;;
    plates)
        stage --example parallel_plates
        "$work/parallel_plates" ;;
    sweep)
        stage --example cap_sweep
        run_csv cap_sweep cap-sweep
        "$python" viz/analyze_experiments.py build/cap-sweep.csv
        preview build/experiments/experiment-comparison.png ;;
    staircase|intersections)
        stage --example tip_laplace
        run_csv tip_laplace "$action" "$action" ;;
    cap)
        stage --example cap_laplace
        run_csv cap_laplace cap-laplace ;;
    mg)
        stage --example surface_profile
        "$work/surface_profile" --mg > "$work/mg.csv"
        mv "$work/mg.csv" build/mg.csv
        "$python" viz/plot_mg.py
        preview build/mg.png ;;
    surface)
        stage --example surface_profile
        echo "Solving 32, 48 and 72 cells per apex radius..."
        "$work/surface_profile" > "$work/profile.csv"
        mv "$work/profile.csv" build/profile.csv
        "$python" viz/plot_surface.py build/profile.csv
        preview build/surface.png ;;
    mv09h)
        if [[ $# -eq 1 ]]; then
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09h.py
            preview build/mv09h/archive-report/endpoints.png
        else
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09h.py "${@:2}"
        fi ;;
    mv09g)
        if [[ $# -eq 1 ]]; then
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09g.py
            preview build/mv09g/archive-report/transfer.png
        else
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09g.py "${@:2}"
        fi ;;
    mv09f)
        if [[ $# -eq 1 ]]; then
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09f.py
            preview build/mv09f/archive-report/sampling.png
        else
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09f.py "${@:2}"
        fi ;;
    mv09e)
        if [[ $# -eq 1 ]]; then
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09e.py
            preview build/mv09e/archive-report/intervals.png
        else
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09e.py "${@:2}"
        fi ;;
    mv09d)
        if [[ $# -eq 1 ]]; then
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09d.py
            preview build/mv09d/archive-report/switching.png
        else
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09d.py "${@:2}"
        fi ;;
    mv09c)
        if [[ $# -eq 1 ]]; then
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09c.py
            preview build/mv09c/archive-report/crossing.png
        else
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09c.py "${@:2}"
        fi ;;
    mv09b)
        if [[ $# -eq 1 ]]; then
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09b.py
            preview build/mv09b/archive-report/selection.png
        else
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09b.py "${@:2}"
        fi ;;
    mv09a)
        if [[ $# -eq 1 ]]; then
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09a.py
            preview build/mv09a/archive-report/timing.png
        else
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv09a.py "${@:2}"
        fi ;;
    mv08b6)
        campaign="${MV08B6_CAMPAIGN:-report}"
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv08b6.py \
            --campaign "$campaign" --workers "${MV08B6_WORKERS:-2}"
        case "$campaign" in
            report) preview build/mv08b6/archive-report/transfer.png ;;
            all) preview build/mv08b6/transfer.png ;;
        esac ;;
    mv08b5)
        campaign="${MV08B5_CAMPAIGN:-report}"
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv08b5.py \
            --campaign "$campaign" --workers "${MV08B5_WORKERS:-2}"
        case "$campaign" in
            report) preview build/mv08b5/archive-report/geometry.png ;;
            all) preview build/mv08b5/geometry.png ;;
        esac ;;
    mv08b4)
        campaign="${MV08B4_CAMPAIGN:-report}"
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv08b4.py \
            --campaign "$campaign" --workers "${MV08B4_WORKERS:-2}"
        case "$campaign" in
            report) preview build/mv08b4/archive-report/comparison.png ;;
            all) preview build/mv08b4/comparison.png ;;
        esac ;;
    mv08b3)
        campaign="${MV08B3_CAMPAIGN:-report}"
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv08b3.py \
            --campaign "$campaign" --workers "${MV08B3_WORKERS:-2}"
        case "$campaign" in
            report) preview build/mv08b3/archive-report/sensitivity.png ;;
            all) preview build/mv08b3/sensitivity.png ;;
        esac ;;
    mv08b2)
        campaign="${MV08B2_CAMPAIGN:-report}"
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv08b2.py \
            --campaign "$campaign" --workers "${MV08B2_WORKERS:-2}"
        output="build/mv08b2"
        if [[ "$campaign" == report ]]; then output="$output/archive-report"; fi
        if [[ -s "$output/optics.png" ]]; then preview "$output/optics.png"; fi ;;
    mv08b)
        campaign="${MV08B_CAMPAIGN:-pilot}"
        output="build/mv08b-$campaign"
        retry_args=()
        if [[ "${MV08B_RETRY:-0}" == 1 ]]; then retry_args+=(--retry); fi
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv08b.py --native \
            --campaign "$campaign" --workers "${MV08B_WORKERS:-2}" --timeout "${MV08B_TIMEOUT:-300}" \
            --output "$output" "${retry_args[@]}"
        for image in hierarchy sensitivity three-level derivatives; do
            if [[ -s "$output/$image.png" ]]; then preview "$output/$image.png"; fi
        done ;;
    mv08)
        output="build/mv08"
        OPENBLAS_NUM_THREADS=1 "$python" viz/mv08.py --output "$output"
        "$python" viz/mv08_report.py "$output"
        preview "$output/local-law-map.png"
        preview "$output/planar-validity-map.png"
        preview "$output/tip-validity-map.png"
        preview "$output/energy-resolved-controls.png" ;;
    mv07cd|mv07cd-planar)
        output="build/mv07cd"
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv07cd_planar.py --output "$output"
        if [[ "$action" == mv07cd-planar ]]; then
            "$python" viz/mv07cd_report.py "$output" --planar-only
        else
            tip_args=()
            if [[ "${MV07CD_BASE_ONLY:-0}" == 1 ]]; then tip_args+=(--base-only); fi
            OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv07_tip.py --native \
                --workers "${MV07CD_WORKERS:-2}" --output "$output" "${tip_args[@]}"
            "$python" viz/mv07cd_report.py "$output"
            preview "$output/tip-cancellation.png"
        fi
        preview "$output/planar-profiles.png"
        preview "$output/planar-sensitivity.png" ;;
    mv07)
        output="build/mv07"
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv07_planar.py --output "$output"
        "$python" viz/mv07_report.py "$output"
        preview "$output/match-locus.png"
        preview "$output/cancellation-window.png" ;;
    mv06)
        output="build/mv06"
        OPENBLAS_NUM_THREADS=1 "$python" viz/mv06_planar.py --output "$output"
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" viz/mv06_tip.py --native \
            --workers "${MV06_WORKERS:-2}" --output "$output"
        "$python" viz/mv06_report.py "$output"
        preview "$output/planar-boundaries.png"
        preview "$output/tip-validity.png" ;;
    ev07l)
        campaign="${EV07L_CAMPAIGN:-pilot}"
        output="build/ev07l-$campaign"
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07l.py --campaign "$campaign" \
            --workers "${EV07L_WORKERS:-2}" --output "$output"
        "$python" scripts/ev07l_report.py "$output" --campaign "$campaign"
        preview "$output/source-convergence.png" ;;
    ev07k)
        campaign="${EV07K_CAMPAIGN:-pilot}"
        output="build/ev07k-$campaign"
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07k.py --campaign "$campaign" \
            --workers "${EV07K_WORKERS:-2}" --output "$output"
        "$python" scripts/ev07k_report.py "$output"
        preview "$output/moment-convergence.png" ;;
    ev07j)
        campaign="${EV07J_CAMPAIGN:-pilot}"
        output="build/ev07j-$campaign"
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07j.py --campaign "$campaign" \
            --workers "${EV07J_WORKERS:-2}" --output "$output"
        "$python" scripts/ev07j_report.py "$output" --campaign "$campaign"
        preview "$output/source-convergence.png" ;;
    ev07i)
        campaign="${EV07I_CAMPAIGN:-pilot}"
        output="build/ev07i-$campaign"
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07i.py --campaign "$campaign" \
            --workers "${EV07I_WORKERS:-2}" --output "$output"
        "$python" scripts/ev07i_report.py "$output"
        preview "$output/group-convergence.png" ;;
    ev07h)
        campaign="${EV07H_CAMPAIGN:-pilot}"
        output="build/ev07h-$campaign"
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07h.py --campaign "$campaign" \
            --workers "${EV07H_WORKERS:-2}" --output "$output"
        "$python" scripts/ev07h_report.py "$output"
        preview "$output/convergence.png" ;;
    ev07g)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07g.py --axis-check --compare-fixed --split-laws --workers "${EV07G_WORKERS:-2}"
        preview build/ev07g/currents.png ;;
    ev07f)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07f.py --axis-check --workers "${EV07F_WORKERS:-2}"
        preview build/ev07f/currents.png ;;
    ev07e)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07e.py --workers "${EV07E_WORKERS:-2}"
        preview build/ev07e/sweep.png ;;
    ev07d)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07d.py --gaps 5 10 15 20 25 30 50 80 --workers "${EV07D_WORKERS:-2}"
        preview build/ev07d/profiles.png ;;
    ev07)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev07.py --cases baseline w110 w110_fixed_contact --levels 10 --workers "${EV07_WORKERS:-1}"
        preview build/ev07/active-fraction.png ;;
    ev06d)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev06d.py --workers "${EV06D_WORKERS:-1}"
        preview build/ev06d/comparison.png ;;
    ev06)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev06.py --refine
        preview build/ev06/planar.png
        preview build/ev06/nanogap.png
        preview build/ev06/charge-diagnostic.png ;;
    ev05)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev05.py
        preview build/ev05/required-loss.png
        preview build/ev05/comparison.png ;;
    ev04c)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev04c.py
        preview build/ev04c/validity.png
        preview build/ev04c/nanogap.png ;;
    ev04)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev04.py
        preview build/ev04/barriers.png
        preview build/ev04/sphere.png
        preview build/ev04/nanogap.png ;;
    ev03)
        OPENBLAS_NUM_THREADS=1 "$python" viz/ev03.py
        preview build/ev03/radius.png
        preview build/ev03/sensitivity.png ;;
    convergence)
        stage --example cap_convergence
        run_csv cap_convergence cap-convergence
        "$python" viz/plot_convergence.py build/cap-convergence.csv
        preview build/convergence.png ;;
    *) echo "Unknown action: $action" >&2; exit 2 ;;
esac
