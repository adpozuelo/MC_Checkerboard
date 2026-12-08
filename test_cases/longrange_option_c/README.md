# Option C long-range corrector

Add an optional namelist to an NVT input. The group is written to restart
inputs when enabled. Species indices refer to the zero-based MC particle
types. Leave `yuk_types` unset to select every species. An interaction is
included when both particle centres belong to selected species.

```fortran
&LongRange_Params
  long_range = .true.
  lr_mode = 'correct'
  n_block = 5
  lr_subsweeps = 0
  yuk_A = 2.1295
  yuk_kappa = 0.05612
  yuk_rc = 6.0
  yuk_types = 0
  lr_check = .false.
/
```

Defaults are `long_range=.false.`, `lr_mode='correct'`, `n_block=1`,
`lr_subsweeps=0`, `yuk_A=0`, `yuk_kappa=0`, `yuk_rc=6`,
`yuk_types=-1` (all entries), and `lr_check=.false.`. Distances, cutoff, and box lengths are in the MC's
reduced length units. Input `yuk_A` gives the amplitude in the dimensionless
interaction `U/kT`. The energy used in MC and LAMMPS is

```text
U = temp * yuk_A * [exp(-yuk_kappa*r)/r - exp(-yuk_kappa*yuk_rc)/yuk_rc]
```

for minimum-image distances below `yuk_rc`. The energy is zero at and
beyond the cutoff. The LAMMPS coefficient is updated if the temperature
changes. A nonzero amplitude requires `yuk_rc <= min(Box)/2`. HMC with
nonzero Yukawa requires SSP. NpT is rejected.

`n_block` counts whole sweeps. With long range enabled and nonzero `yuk_A`,
setting `lr_subsweeps` to `1`, `2`, `4`, or `8` overrides `n_block`. A value
of `k` makes each non-HMC iteration run `8/k` corrected blocks of `k`
checkerboard sub-sweeps each. A sub-sweep is one call to `subsweepgpu`.
Periodic and final statistics report `block=k sub-sweeps` and count each
sub-sweep block and each separately corrected move batch. Setting
`lr_subsweeps=0` selects whole-sweep blocks. HMC scheduling and correction
are unchanged.

`correct` samples the Metropolis decision with the host RNG for uphill
proposals. `measure` retains every proposal and logs its change in energy,
both in MC units and divided by temperature. The periodic and final statistics
give mean and sample variance of the proposal changes, actual acceptance,
mean Metropolis probability and the estimate `exp(-Var(dU/T)/2)`. The last
two are useful for measure runs, whose actual acceptance is always one.
`LR sample` gives the step, total energy per particle, Yukawa energy per
particle and total virial pressure. The MC energy accumulator, checkpoint
drift diagnostics, and NetCDF per-atom energies and frame pressures use their
existing short-range calculations.

## Reversibility and rollback

- The checkerboard sweep selects offsets independently and uniformly with
  replacement. Each sub-sweep selects particles with replacement. This
  differs from visiting every sublattice once in a randomly permuted order.
- Whole-sweep blocks randomly execute the scheduled operators forward or in
  reverse, including the swap sub-pass order. This symmetrizes the
  sweep–shift–swap–AVBMC composition. Block boundaries are scheduled by
  iteration, independently of the configuration. Output, HMC, equilibration,
  and the final iteration can all shorten blocks. An AVBMC or VMMC batch
  scheduled on an HMC iteration receives its own correction after HMC.
- In sub-sweep mode the independently sampled offsets give the same sequence
  probability in either order. With reversible short-range sub-sweeps, the
  block proposal is already reversible and consumes no direction draw. The
  state-independent cell shift runs between blocks, after the last sub-sweep
  block of the iteration. The shift translates all particles together and
  leaves pair distances invariant in real arithmetic. Any scheduled swap,
  AVBMC, or VMMC batch then runs in its own corrected block, in that order.
- `Shift_Cells` applies a random signed global translation and changes cell
  membership. There is no separate grid-offset scalar. Rebuilding cells
  from fractional `R` can change cell ordering and rounding, so rollback
  copies back the saved cell arrays and calls `CB_system_energy_gpu(1)`
  to refresh device cells and recompute energy. The saved short-range
  accumulator is restored separately. `lr_check` checks the recomputed
  energy, `R`, `Q`, species, and accumulator on rejection.
- AVBMC builds its graph from the current proposal state each time. Its
  local graphs are discarded at return, and cluster output runs after the
  decision. Its existing configurational-bias acceptance includes the
  forward/reverse selection and Rosenbluth weights. Host and cuRAND streams
  continue to advance after a rejection.
- Changing displacements or swap cadence is confined to equilibration for
  nonzero amplitude. The zero-amplitude control follows the legacy move,
  adaptation, and RNG schedule even when `lr_subsweeps` is positive.
- The reversibility argument assumes reversible short-range kernels and fixed
  temperature. The default SSP HMC move draws Maxwell–Boltzmann momenta and
  uses the same MC potential energy at both Metropolis endpoints. LAMMPS
  integrates the analytic or tabulated SSP forces with the shifted Yukawa
  overlay and supplies the rigid-body kinetic energy. The HMC argument assumes
  fixed rigid geometry and reversibility up to floating-point roundoff.
- `hmc_mb_velocities = .false.` restores the legacy HMC move for comparison.
  See the [HMC validation suite](../hmc_exact/README.md) for momentum and
  short-range energy diagnostics and an Option C ensemble comparison.

## Validation commands

The scripts generate all configurations, potential tables, logs and
trajectory output under
`/tmp/claude-1000/s/716286265242/scratchpad/`. They use Python's standard
library, Bash and NVFortran.

```bash
scratch=/tmp/claude-1000/s/716286265242/scratchpad
mkdir -p "$scratch/baseline"
git archive HEAD src | tar -xf - -C "$scratch/baseline"

# On this machine the current LAMMPS bindings hit an NVFortran 25.9 callback
# interface error on a clean compile. This installed source has the compatible
# callback declaration. The link still uses lammps_latest/build/liblammps.so.
finclude="$HOME/lammps-10Sep2025/fortran"
make -C src -j6 v3 LAMMPSINC="$finclude" \
    BUILDDIR="$scratch/option-c-clean/build" BINDIR="$scratch/option-c-clean/bin"
make -C "$scratch/baseline/src" -j6 v3 LAMMPSINC="$finclude" \
    BUILDDIR="$scratch/baseline/clean-build" BINDIR="$scratch/baseline/clean-bin"

export BUILD_DIR="$scratch/option-c-clean/build"
export OPTION_BIN="$scratch/option-c-clean/bin/MCCB-gpu-v3"
export BASELINE_BIN="$scratch/baseline/clean-bin/MCCB-gpu-v3"
LAMMPSLIB="$HOME/lammps_latest/build-metad" test_cases/longrange_option_c/run.sh cpu
test_cases/longrange_option_c/run.sh controls
test_cases/longrange_option_c/run.sh ensemble
test_cases/longrange_option_c/run.sh measure
test_cases/longrange_option_c/run.sh hmc
```

| Test | Setup and check | Result (GPU, aquiles RTX A2000, 2026-12-07) |
| --- | --- | --- |
| T0 | Build v3; compare seeded WCA run with HEAD | Energy trace, trajectory and restart identical byte for byte. |
| T1 | Zero-amplitude run against option off | Byte-identical; 12/12 blocks accepted. |
| T2 | Random GPU/host sum; strong-Yukawa rollback | Host/GPU difference 1.1e-13 on 696.3; 40 bit-exact rollbacks. |
| T3 | 500 WCA particles, density 0.356, Yukawa in the reference table vs Option C with n_block 1, 2, 5 (10,000 equilibration + 40,000 production sweeps, 20-sweep-sample batches) | E/N, U_long/N and P agree within 1.8 standard errors (acceptance 0.859, 0.832, 0.706). |
| T4 | 2,400 SSP particles (1,200 selected), T=0.15, A=2.1295, kappa=0.05612, rc=6; 5,000 measure sweeps per n_block 1, 2, 5, 10, 50 | Uphill-block acceptance 0.114, 0.081, 0.063, 0.034, 0.004; sd(dU) 1.03, 1.54, 2.30, 3.13, 6.24. The Gaussian estimate exp(-Var/2) is not usable (non-Gaussian dU). Not equilibrated. |
| T5 | Analytic and table SSP, HMC on steps 7, 14, 21, `lr_check` on (LAMMPS on CPU) | Host Yukawa and LAMMPS full-minus-short agree to about 4e-13; finite energies. |

The main LAMMPS build must be launched through `mpirun -np 1` (see
`~/lammps_latest/env.sh`); starting MCCB directly aborts in `MPI_Init`.
The ensemble check does not cover AVBMC or swap moves.


### Sub-sweep blocks (`lr_subsweeps`)

| Check | Result |
| --- | --- |
| Regression controls (T0, T1, T2) on the sub-sweep build | Unchanged: byte-identical with the option off and with `yuk_A=0`; 40 bit-exact rollbacks. |
| Rollback with `lr_subsweeps=2`, strong Yukawa, `lr_check` | 480 bit-exact rollbacks; 480 blocks for 120 sweeps. |
| T3 with 1, 2, 4 sub-sweeps (acceptance 0.939, 0.916, 0.891) | E/N, U_long/N, P within 1.2 standard errors of the reference (0.3, 0.5, 1.2 max). |
| T4 `measure` with 1, 2, 4, 8 sub-sweeps | sd(beta dU) 2.58, 3.64, 5.14, 7.19; uphill acceptance 0.276, 0.208, 0.149, 0.108 (8 sub-sweeps reproduces the one-sweep result). |

All six ensemble comparisons (3 whole-sweep, 3 sub-sweep) lie within 1.7
standard errors. Neither the ensemble test nor the sub-sweep runs include
AVBMC or swap moves.

## Files

- `src/mod_longrange.cuf` implements Yukawa sums, the block acceptance
  decision and statistics.
- `src/Main.cuf` schedules proposals, rollback, output and equilibration.
- `src/MCsweep_Checkerboard.cuf` provides partial checkerboard sweeps and the
  reverse ordering of swap passes.
- `src/Read_input_data_nml.cuf` reads, echoes, validates ensemble settings and
  writes the optional group to restart inputs.
- `src/Tools.cuf` accepts a total energy for thermodynamic averages.
- `src/mod_clusters.cuf` can build the AVBMC graph without writing proposed
  cluster configurations.
- `src/lammps_hmc_wrapper.cuf` adds the SSP overlays and energy diagnostic.
- `src/Makefile` adds the module and its build dependencies.
- `Changelog.md` records the feature under Unreleased.
- `isotropic.nml` and `yukawa.nml` are validation input templates.
- `prepare.py` generates configurations, tables and scenario inputs.
- `run.sh` runs the validation groups, and `summarize.py` compares the results.
- `test_yukawa.cuf` tests the host calculation, RNG and GPU agreement and
  analyzes reference trajectory frames.
- `test_lammps.cuf` checks the generated pair setup and LAMMPS energy
  difference on a fixed configuration.
