#!/usr/bin/env bash
# Run any validation group in a fresh scratch directory.
set -euo pipefail

here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(cd -- "$here/../.." && pwd)
scratch=/tmp/claude-1000/s/716286265242/scratchpad
suite=${1:-all}
arch=${ARCH:-v3}
option_bin=${OPTION_BIN:-"$repo/bin/MCCB-gpu-$arch"}
build_dir=${BUILD_DIR:-"$repo/src/build/$arch"}
baseline_bin=${BASELINE_BIN:-}
lammps_lib=${LAMMPSLIB:-"$HOME/lammps_latest/build"}
nvfortran=${NVFORTRAN:-/opt/nvidia/hpc_sdk/Linux_x86_64/2025/compilers/bin/nvfortran}
mkdir -p "$scratch"
work=$(mktemp -d "$scratch/test-XXXXXX")
printf 'Validation output in %s\n' "$work"
python3 "$here/prepare.py" "$work/cases"
work=$work/cases

compile() {
    "$nvfortran" -cuda -gpu=cc86 -tp="x86-64-$arch" -I"$build_dir" "$@"
}

run_case() {
    local case=$1 binary=${2:-"$option_bin"}
    if ! (cd "$work/$case" && "$binary" input.nml >run.log 2>&1) ||
        ! grep -q 'Simulation completely finished' "$work/$case/run.log"; then
        tail -n 25 "$work/$case/run.log"
        return 1
    fi
}

summary() {
    python3 "$here/summarize.py" "$work" "$1"
}

if [[ $suite != controls && $suite != ensemble && $suite != measure && $suite != hmc && $suite != cpu && $suite != all ]]; then
    printf 'Usage: %s [all|controls|ensemble|measure|hmc|cpu]\n' "$0" >&2
    exit 2
fi
if [[ $suite == cpu || $suite == controls || $suite == ensemble || $suite == all ]]; then
    compile "$here/test_yukawa.cuf" "$build_dir/mod_longrange.o" -o "$work/test_yukawa"
fi
if [[ $suite == cpu ]]; then
    "$work/test_yukawa" host
    objects=()
    for object in "$build_dir"/*.o; do
        case $(basename -- "$object") in
            Main.o|netcdf_trajectory.o) ;;
            *) objects+=("$object") ;;
        esac
    done
    compile "$here/test_lammps.cuf" "${objects[@]}" -cudalib=curand \
        -L"$lammps_lib" -Wl,-rpath,"$lammps_lib" -llammps -o "$work/test_lammps"
    for style in analytic table; do
        mkdir "$work/cpu-$style"
        cp -P "$work/ssp-table"/salr_lmp*.dat "$work/cpu-$style/"
        (cd "$work/cpu-$style" && OMP_NUM_THREADS=1 "$work/test_lammps" "$style" >run.log 2>&1)
    done
    summary lammps
fi
if [[ $suite == controls || $suite == all ]]; then
    : "${baseline_bin:?Set BASELINE_BIN to a v3/v4 build from HEAD}"
    run_case baseline "$baseline_bin"
    for case in off zero rollback; do run_case "$case"; done
    "$work/test_yukawa" gpu
    summary controls
fi
if [[ $suite == ensemble || $suite == all ]]; then
    for case in reference correct-1 correct-2 correct-5; do run_case "$case"; done
    (cd "$work/reference" && "$work/test_yukawa" trajectory >yukawa.dat)
    summary ensemble
fi
if [[ $suite == measure || $suite == all ]]; then
    for n in 1 2 5 10 50; do run_case "measure-$n"; done
    summary measure
fi
if [[ $suite == hmc || $suite == all ]]; then
    for style in analytic table; do run_case "ssp-$style"; done
    summary hmc
fi
