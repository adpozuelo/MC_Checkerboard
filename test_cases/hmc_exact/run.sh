#!/usr/bin/env bash
# Run in isolated scratch directories, with one simulation at a time.
set -euo pipefail

here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(cd -- "$here/../.." && pwd)
suite=${1:-cpu}
arch=${ARCH:-v3}
option_bin=${OPTION_BIN:-"$repo/bin/MCCB-gpu-$arch"}
build_dir=${BUILD_DIR:-"$repo/src/build/$arch"}
lammps_lib=${LAMMPSLIB:-"$HOME/lammps_latest/build"}
nvfortran=${NVFORTRAN:-/opt/nvidia/hpc_sdk/Linux_x86_64/2025/compilers/bin/nvfortran}
work=$(mktemp -d "${TMPDIR:-/tmp}/mccb-hmc-exact.XXXXXX")
printf 'Validation output in %s\n' "$work"

case $suite in
    cpu|ensemble|controls|all) ;;
    *) printf 'Usage: %s [cpu|ensemble|controls|all]\n' "$0" >&2; exit 2 ;;
esac
export OMP_NUM_THREADS=1
launcher=("${MPIRUN_MAIN:-mpirun}" -np 1 --bind-to none)
if [[ ${LAMMPS_SINGLETON:-0} == 1 ]]; then launcher=(); fi

if [[ $suite == cpu || $suite == all ]]; then
    objects=()
    for object in "$build_dir"/*.o; do
        case $(basename -- "$object") in
            Main.o|netcdf_trajectory.o) ;;
            *) objects+=("$object") ;;
        esac
    done
    "$nvfortran" -cuda -gpu=cc86 -tp="x86-64-$arch" -I"$build_dir" "$here/test_momenta.cuf" \
        "${objects[@]}" -cudalib=curand -L"$lammps_lib" -Wl,-rpath,"$lammps_lib" -llammps -o "$work/test_momenta"
    if ! (cd "$work" && "${launcher[@]}" ./test_momenta >cpu.log 2>&1); then
        tail -n 25 "$work/cpu.log"
        if [[ -f $work/lammps_screen.log ]]; then tail -n 25 "$work/lammps_screen.log"; fi
        exit 1
    fi
    cat "$work/cpu.log"
fi

run_case() {
    local case=$1 binary=$2
    if ! (cd "$work/$case" && "${launcher[@]}" "$binary" input.nml >run.log 2>&1) ||
        ! grep -q 'Simulation completely finished' "$work/$case/run.log"; then
        tail -n 25 "$work/$case/run.log"
        return 1
    fi
}

if [[ $suite == controls || $suite == all ]]; then
    : "${BASELINE_BIN:?Set BASELINE_BIN to the v3/v4 build from before this change}"
    python3 "$here/ensemble.py" prepare-controls "$work"
    for kind in short yukawa; do
        run_case "$kind-baseline" "$BASELINE_BIN"
        run_case "$kind-new" "$option_bin"
        for output in run-data.dat trajectory.lammpstrj data.restart; do
            cmp "$work/$kind-baseline/$output" "$work/$kind-new/$output"
        done
        printf '%s: energy, trajectory and restart data match byte for byte\n' "$kind"
    done
fi
if [[ $suite == ensemble || $suite == all ]]; then
    python3 "$here/ensemble.py" prepare-ensemble "$work"
    for case in "$work"/{mc,mb,legacy}-[0-9]*; do
        run_case "${case##*/}" "$option_bin"
    done
    python3 "$here/ensemble.py" compare "$work"
fi
