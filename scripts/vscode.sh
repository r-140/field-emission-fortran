#!/usr/bin/env bash
# Give GDB and Modern Fortran stable paths to fpm's debug artifacts.
set -euo pipefail
cd "$(dirname "$0")/.."
fpm build --tests --profile debug --build-dir build/ide
shopt -s nullglob
apps=(build/ide/*/app/field-emission-fortran)
interfaces=(build/ide/*/testdrive.mod)
if (( ${#apps[@]} != 1 || ${#interfaces[@]} != 1 )); then
    echo "Expected one debug configuration. Move build/ide aside and rerun the task." >&2
    exit 1
fi
root=$(dirname "$(dirname "${apps[0]}")")
mkdir -p build/debug build/modules build/lint
for program in "$root"/{app,example,test}/*; do
    if [[ -f $program && -x $program ]]; then ln -srf -t build/debug "$program"; fi
done
ln -srf -t build/modules "$(dirname "${interfaces[0]}")"/*.mod
