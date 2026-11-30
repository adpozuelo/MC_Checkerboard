# 3D virtual-move Monte Carlo validation

Run the commands from the repository root with the NVIDIA HPC SDK and Python
with NumPy. The build products go under `bin_dev2100/`.

```bash
make -C src v3 -j8 LAMMPS_DIR="$HOME/lammps_previous" \
    BINDIR="$PWD/bin_dev2100" BUILDDIR="$PWD/bin_dev2100/build"
make -C src v4 -j8 LAMMPS_DIR="$HOME/lammps_previous" \
    BINDIR="$PWD/bin_dev2100" BUILDDIR="$PWD/bin_dev2100/build-v4"
```

## Host checks

```bash
test_cases/vmmc3d/build_host_checks.sh
python3 test_cases/vmmc3d/cases.py host --binary bin_dev2100/vmmc3d-host \
    --legacy bin_dev2100/vmmc3d-host-294
```

The probes use the production input and energy routines with device uploads
omitted. The legacy probe uses the 2.9.4 reader and pair evaluators at
`f957543`. The test compares step-zero host energies to relative tolerance
`1e-6` and checks HS for overlaps.

The rotation test evaluates 4,000 random pairs per model in an orthorhombic
periodic box. It uses a boundary-adjacent pivot, random axes and angles,
tetrahedral SSP patches, and torsional LJG with explicit reference vectors.
The host TABLE check also checks the overlap sentinel below the minimum table
radius. Applying the rotation's conjugate to the orientations is a negative
control. Disabling torsion in the LJG test verifies that the fixture probes
the torsion term.

Batch checks recompute the full host energy after every batch while retaining
the incremental accumulator. They cover all five models, a 128-particle SSP
case, a change in box length between batches, restart input and invalid
controls.

## GPU smoke and canonical sampling

```bash
python3 test_cases/vmmc3d/cases.py gpu-smoke --binary bin_dev2100/MCCB-gpu-v3 \
    --legacy bin_dev294/MCCB-gpu-v3
MCCB_VMMC_DUMP="$PWD/bin_dev2100/vmmc-sampling.json" \
    python3 test_cases/vmmc3d/cases.py gpu-sampling --binary bin_dev2100/MCCB-gpu-v3
```

Point `--legacy` at a 2.9.4 binary built for the same GPU. The smoke cases
compare the disabled path's step-zero energies (relative tolerance
`1e-6`), thermodynamic samples and trajectories against that binary for
HS, LJ and SSP. The VMMC smoke cases check batch counts, host/GPU drift
and final host and GPU energies for LJ, TABLE, LJG, SSP and SB. The TABLE
case also schedules NpT volume moves.

Sampling defaults to four modes (plain MC, VMMC-only, MC+VMMC and
MC+AVBMC+VMMC) with eight independent seeds per mode. The first mode must
be plain MC. Each result compares energy per particle, virial pressure
and the fractions of particles in clusters of size 1, 2, 3 and ≥4 to
plain MC, with a threshold of three combined standard errors of the
independent replica means. LJ and TABLE use a center-distance bond cutoff
of 1.35. SSP uses the site–site cutoff. The final VMMC histograms record
attempted and accepted pseudocluster sizes, including cutoff rejections.
LJ4 and TABLE4 require size >2 on more than 0.1% of attempts and at least
one accepted move of that size.

The cases are a strongly bound four-particle LJ system, the same shifted
potential on a table, a three-particle tetrahedral SSP system and a
128-particle weakly bound SSP system. Use `--labels LJ4 TABLE4` to select
cases or `--modes plain only` to select a subset of modes. Set
`MCCB_VMMC_DUMP` to write every comparison, pass or fail, and the raw
pseudocluster histograms to JSON. Use `--device` to select the GPU and
`--work` to choose a parent directory for the retained fixtures and logs.

`--modes` also accepts `avbmc` (MC+AVBMC without VMMC), and `MCCB_VMMC_SEEDS`
(comma-separated) replaces the default eight seeds. `MCCB_VMMC_DEVICES` (GPU
indices) and `MCCB_VMMC_PER_GPU` spread replicas over several GPUs; a single GPU
shared by many processes slows every replica sharply.

Results at 2.10.0: LJ4 and TABLE4 with plain, vmmc and only and 16 fresh seeds
agree within 1.5 sigma in every metric. Eight-seed runs gave isolated 3-3.5 sigma
deviations in LJ4 and TABLE4 that did not reproduce, so use 16 seeds when a
strong-binding case is borderline. With the 2.10.1 AVBMC index fix, `avbmc` and `both` also agree for LJ4 within
2.2 sigma (16 seeds); before the fix they failed at 4-8 sigma. `avbmc_k1` and
`avbmc_m1` are diagnostic modes (one Rosenbluth trial; one attempt per call).

