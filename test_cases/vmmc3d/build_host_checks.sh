#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
nvfortran=${NVFORTRAN:-/opt/nvidia/hpc_sdk/Linux_x86_64/2025/compilers/bin/nvfortran}
bindir=${BINDIR:-"$PWD/bin_dev2100"}
builddir=${BUILDDIR:-"$bindir/build"}
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
flags=(-O3 -tp=x86-64-v3 -gpu=cc75,cc86,cc89,cc90,cc120 -I"$builddir")

# Keep the production parser and TABLE interpolation. Omit CUDA symbol uploads.
host_reader() {
    sed -E '/^[[:space:]]*[[:alnum:]_]+_dev[[:space:]]*=/d'
}

host_reader < src/Read_input_data_nml.cuf > "$scratch/read_input_host.cuf"
"$nvfortran" "${flags[@]}" -c "$scratch/read_input_host.cuf" -o "$scratch/read_input_host.o"
objects=("$builddir"/{Definitions,potential_functions,Tools,InitializeCheckerboard}.o)
"$nvfortran" -cuda "${flags[@]}" test_cases/vmmc3d/host_checks.f90 "${objects[@]}" \
    "$builddir"/{energy,mod_vmmc}.o "$scratch/read_input_host.o" -o "$bindir/vmmc3d-host"

# Use the 2.9.4 reader and pair evaluators for the step-zero host comparison.
git show f957543:src/Read_input_data_nml.cuf | host_reader > "$scratch/read_input_294.cuf"
git show f957543:src/energy.cuf > "$scratch/energy_294.cuf"
for name in read_input_294 energy_294; do
    "$nvfortran" "${flags[@]}" -c "$scratch/$name.cuf" -o "$scratch/$name.o"
done
"$nvfortran" -cuda "${flags[@]}" test_cases/ljg_torsion_consistency/host_energy.f90 "${objects[@]}" \
    "$scratch"/{read_input_294,energy_294}.o -o "$bindir/vmmc3d-host-294"
