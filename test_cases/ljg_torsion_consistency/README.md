# LJG torsion consistency regression

The fixture has eight particles in four dimers with two patches per particle.
The tilted reference vectors and nonzero preferred angles exercise the sign of
the dihedral and wrapping across ±π. The NumPy calculation rotates the
references and projects them directly onto the plane normal to each bond.
The equal-vector fixture uses the patch axes as references and checks the
2.9.2 result. The host probe also checks parallel references, for which every
torsional patch pair is skipped and the total energy is zero.

Run from the repository root with NumPy and the NVIDIA HPC SDK available.

```bash
make -C src v3 -j8 LAMMPS_DIR="$HOME/lammps_previous" BINDIR="$PWD/bin_dev293"
python3 test_cases/ljg_torsion_consistency/check.py --gpu-bin bin_dev293/MCCB-gpu-v3
```

The GPU run compares the step-zero CPU and GPU energies to NumPy and to each
other at relative tolerance `1e-5`. It performs 245 translation and rotation
sweeps in each case, checks all 35 checkpoint drift values against
`64 * eps(float32) * max(|E_initial|, |E_checkpoint|)`, and requires the
checkpoint energies to vary. Checkpoints fall between the periodic energy
resets at `5 * Nsave`. Set `--device` to select a GPU and add `--legacy-gpu`
with the path to a 2.9.2 GPU executable to compare the equal-vector result
directly at relative tolerance `1e-6`.

## Host-only run

The host probe uses the production input and energy routines. It compiles a
temporary copy of the reader with its six device uploads omitted so it can
run without a CUDA device.

```bash
# Use the same nvfortran as the v3 build.
host_dir=$(mktemp -d)
sed '/^[[:space:]]*\(eps_R\|eps_CSW\|rw_CSW\|alpha_CSW\|rc_CSW\|pot_int\)_dev = /d' \
    src/Read_input_data_nml.cuf > "$host_dir/read_input_host.cuf"
nvfortran -c -O3 -tp=x86-64-v3 -gpu=cc75,cc86,cc89,cc90,cc120 -Isrc/build/v3 \
    "$host_dir/read_input_host.cuf" -o "$host_dir/read_input_host.o"
nvfortran -cuda -gpu=cc75,cc86,cc89,cc90,cc120 -tp=x86-64-v3 -Isrc/build/v3 \
    test_cases/ljg_torsion_consistency/host_energy.f90 \
    src/build/v3/{Definitions,potential_functions,Tools,energy,InitializeCheckerboard}.o \
    "$host_dir/read_input_host.o" -o bin_dev293/ljg-torsion-host
python3 test_cases/ljg_torsion_consistency/check.py --host-bin bin_dev293/ljg-torsion-host
```

For a direct comparison against 2.9.2, build the same probe with the release's
sources and use `--legacy-host` in addition to `--host-bin`. The tilted case
should fail on 2.9.2 and the equal-vector energies should agree within `1e-6`.
The commands below use the 2.9.2 source revision that preceded this fix.

```bash
legacy_dir=$(mktemp -d)
for name in Definitions potential_functions Tools Read_input_data_nml energy InitializeCheckerboard; do
    git show "b1badd1:src/$name.cuf" > "$legacy_dir/$name.cuf"
done
sed -i '/^[[:space:]]*\(eps_R\|eps_CSW\|rw_CSW\|alpha_CSW\|rc_CSW\|pot_int\)_dev = /d' \
    "$legacy_dir/Read_input_data_nml.cuf"
for name in Definitions potential_functions Tools Read_input_data_nml energy InitializeCheckerboard; do
    nvfortran -c -O3 -tp=x86-64-v3 -gpu=cc75,cc86,cc89,cc90,cc120 \
        -module "$legacy_dir" -I"$legacy_dir" "$legacy_dir/$name.cuf" -o "$legacy_dir/$name.o"
done
nvfortran -cuda -gpu=cc75,cc86,cc89,cc90,cc120 -tp=x86-64-v3 -I"$legacy_dir" \
    test_cases/ljg_torsion_consistency/host_energy.f90 \
    "$legacy_dir"/{Definitions,potential_functions,Tools,energy,InitializeCheckerboard,Read_input_data_nml}.o \
    -o "$legacy_dir/ljg-torsion-host"
python3 test_cases/ljg_torsion_consistency/check.py \
    --host-bin bin_dev293/ljg-torsion-host --legacy-host "$legacy_dir/ljg-torsion-host"
```
