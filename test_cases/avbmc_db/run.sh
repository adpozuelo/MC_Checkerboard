#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
root=$(cd ../.. && pwd)
compiler=${NVFORTRAN:-nvfortran}
if [[ -z ${NVFORTRAN:-} ]] && ! command -v "$compiler" >/dev/null; then
    compiler=/opt/nvidia/hpc_sdk/Linux_x86_64/25.9/compilers/bin/nvfortran
fi
# Keep compiler outputs inside the probe directory, including scratch files.
build=$(mktemp -d "$PWD/.build.XXXXXX")
trap 'rm -rf "$build"' EXIT
export TMPDIR="$build"
steps=${1:-500000}
replicas=${2:-16}
python3 instrument.py "$root/src/mod_avbmc.cuf" "$build"
cd "$build"
"$compiler" "${PROBE_OPT:--O3}" -tp=x86-64-v3 -c definitions.f90 -o Definitions.o
for variant in original_4 original_0 fixed_4 fixed_0; do
    "$compiler" "${PROBE_OPT:--O3}" -tp=x86-64-v3 -c "avbmc_${variant}.f90" -o mod_avbmc.o
    "$compiler" "${PROBE_OPT:--O3}" -tp=x86-64-v3 Definitions.o mod_avbmc.o ../probe.f90 -o probe
    ./probe "$steps" "$replicas" "$variant"
done
