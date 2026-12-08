# SSP HMC validation

The suite runs each case in a fresh scratch directory and starts one process
at a time. `cpu` uses CPU LAMMPS and needs no GPU. `ensemble` and `controls`
use CUDA for the checkerboard sweeps. The ensemble uses CPU LAMMPS for the
MD proposals.

```bash
source "$HOME/lammps_latest/env.sh"
export LD_LIBRARY_PATH="$HOME/lammps_latest/build:$OPAL_PREFIX/lib:${LD_LIBRARY_PATH:-}"
make -C src v3 LAMMPSINC="$HOME/lammps-10Sep2025/fortran"
test_cases/hmc_exact/run.sh cpu
test_cases/hmc_exact/run.sh ensemble
BASELINE_BIN=/path/to/pre-change/MCCB-gpu-v3 test_cases/hmc_exact/run.sh controls
```

Set `BUILD_DIR` and `OPTION_BIN` for an out-of-tree build. For the existing
CPU LAMMPS build that supports direct singleton startup, use
`LAMMPS_SINGLETON=1 LAMMPSLIB="$HOME/lammps_latest/build-metad"` for `cpu`.
Use the baseline from the same commit before this change, built with the same
compiler and CUDA settings, for the byte comparison.

## CPU checks

- The 64-body fixture draws 2,048 sets of momenta using the production
  refresh. It checks repeatability, preservation of the host MC RNG state,
  and the mean and variance of the post-`run 0` kinetic energy. With
  $d=6N$ degrees of freedom, the expected mean per DOF is $T/2$ and
  the expected total variance is $dT^2/2$. The checks allow five sampling
  standard errors. The test also reverses a 12-step MD trajectory.
- The legacy draw fixes the unprojected atomic KE. Rigid-body projection
  discards some of that KE, so the legacy body KE has nonzero variance.
  The test reports both legacy measurements.
- The same fixture contains an attractive unlike SSP pair. With Yukawa off,
  it compares LAMMPS `compute pe` with the MC host `System_energy` and
  reports a warning above $10^{-8}$ relative difference. In this fixture
  LAMMPS gave $-1.192054787440733$ and MC gave $-1.192054986953735$.
  LAMMPS minus MC was $+1.9951300\times10^{-7}$, or
  $1.6736896\times10^{-7}$ relative. HMC with nonzero Yukawa therefore
  takes both endpoint PEs from the Option C energy routines. The LAMMPS
  force field generates the proposal.

In LAMMPS 10Sep2025, `src/RIGID/fix_rigid.cpp` uses
`reinitflag || !setupflag` in `FixRigid::init`. The wrapper recreates
the fix for each refresh, so the first `run 0` calls
`setup_bodies_dynamic` even with `reinit no`. That routine sums
$m_i v_i$ and $(r_i-r_{COM})\times m_i v_i$ for each body.
`FixRigid::setup` calls `set_v` to replace atom velocities with the
corresponding rigid velocities. The atom-wise sum in `src/compute_ke.cpp`
then equals the rigid translational plus rotational KE. The
`rigid/nve` subclass uses the palindromic NO_SQUISH rotation in
`src/RIGID/fix_rigid_nh.cpp` with velocity Verlet translation.
Recreating a rigid fix diagonalizes the inertia tensor again. A regular
tetrahedron with equal patch masses has degenerate principal moments, and
its axes can change between the forward and reverse runs. The production
refresh uses a fixed mass sequence in patch order with the same total
patch mass. This makes the tetrahedral axes reproducible up to sign. The
test measured a round-trip error of $2.22\times10^{-15}$ in site positions,
compared with $2.75\times10^{-7}$ with equal patch masses when recreating the
fix. The argument assumes distinct moments and an SSP geometry whose first
two patch vectors define its orientation. The wrapper stores MC positions
and quaternions in single precision, so the complete coordinate round trip
has additional roundoff.

The measured mean KE per DOF was 0.0767254 (expected 0.0770000). Total
KE variance was 4.38365 (expected 4.55347). The legacy post-projection
variance was 2.28410, and the unprojected variance was
$3.60\times10^{-25}$.

## GPU cases

- `ensemble` uses 256 tetrahedral SSP bodies of two species in a cubic box
  of side $12.6\sigma$, at $T=0.18$. Yukawa acts on species 0 with
  $A=2.1295$, $\kappa=0.05612$, and $r_c=6.0\sigma$. Each arm has
  six independent seeds, 1,200 equilibration sweeps, and 2,400 production
  sweeps. HMC runs every seventh iteration with 12 MD steps at
  $\Delta t=0.001$. The script compares Option C alone, Option C with
  default MB HMC, and Option C with legacy HMC. It estimates standard
  errors from the independent chain means for total potential energy per
  body and largest DBSCAN cluster size, and requires the first two arms to
  agree within two combined standard errors for both observables. It
  reports the legacy comparison without applying that criterion.
- `controls` compares `run-data.dat`, `trajectory.lammpstrj`, and
  `data.restart` byte for byte with the baseline for two 40-sweep runs
  with HMC disabled, one with Yukawa and one without.

Measured results (RTX PRO 4500 Blackwell, 2026-12-08). The byte controls pass.
With `HMC_TEST_SEEDS=24 HMC_TEST_STEPS=7200` the arms give total potential
energy per body 0.045 +- 0.042 (Option C alone), -0.028 +- 0.028 (exact HMC)
and -0.049 +- 0.016 (legacy), and largest cluster 12.4 +- 1.8, 14.2 +- 1.4
and 15.0 +- 1.0. Exact HMC versus Option C alone: 1.4 and 0.8 combined
standard errors; legacy versus Option C alone: 2.1 and 1.3. The ensemble has
little power to separate the legacy draw at this size.

`HMC_TEST_SEEDS=N` (default 6) and `HMC_TEST_STEPS=M` (default 3600) enlarge
the ensemble for a more powerful comparison.
