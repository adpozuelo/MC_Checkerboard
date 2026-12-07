# HANDOFF — exact long-range correction for hybrid MC (SSP + A–A Yukawa)

Written 2026-12-07 on the ladon cluster by the Claude Code session
"Sanchez-Burgos vs Palaia", to be resumed on **aquiles** (local GPU).
Repository state at hand-off: `main` = `origin/main`, release **2.10.2**
(tag `v2.10.2`), `submission_flat/` synchronized (commit `2080a81`).

---

## STATUS UPDATE (2026-12-07, aquiles) — option C implemented and validated

Option C is implemented (`src/mod_longrange.cuf`, `&LongRange_Params`, see README
and `test_cases/longrange_option_c/README.md`), tested on the GPU and merged to
`main` (unreleased, no version bump). `submission_flat/` and the CPC manuscript
(`manuscript_cpc/`, new sec. "Exact Long-Range Corrector", verification
subsection and `&LongRange_Params` table) are updated.

* Validated: byte-identical with the option off and with `yuk_A=0`; bit-exact
  rollback; host/GPU Yukawa 1e-13; ensemble equivalence with a long-range-cell
  reference (WCA + Yukawa) within 1.7 standard errors for 1-5 sweep and 1-4
  sub-sweep blocks; host Yukawa vs LAMMPS overlay 4e-13 (analytic and table SSP).
* Acceptance (N=2400 SSP, T=0.15, A=2.1295, kappa=0.05612, Rc=6, not equilibrated):
  uphill-block acceptance 0.276 / 0.208 / 0.149 / 0.108 for 1 / 2 / 4 / 8
  sub-sweeps (8 = one sweep). Sub-sweep blocks (`lr_subsweeps`) are needed.
* NOT done: H r=1 campaign runs at N=6400 from the MD state / the gas (item 3 of
  the validation plan) and the cost comparison with variant B (item 4); AVBMC and
  swap moves inside nested blocks are untested.
* Known issue, pre-existing: the HMC step draws velocities with `velocity create`
  (fixed kinetic energy), not Maxwell-Boltzmann, so the HMC move is not strictly
  exact when U_long != 0 (the manuscript HMC section still says
  Maxwell-Boltzmann). Needs a Gaussian momentum draw (separate fix).
* The main LAMMPS build must be launched through `mpirun -np 1`
  (`source ~/lammps_latest/env.sh`); direct launch aborts in `MPI_Init`.

---

## 1. Goal

Make Monte Carlo with MC_Checkerboard sample **exactly** the Hamiltonian
H = U_short + U_long, where U_short is a model with short-range cells
(here the campaign2 SSP potential, range 1.35σ) and U_long is a smooth,
longer-range term (here a repulsive Yukawa between scaffold centres A–A,
range 6σ), **without** paying the cost of cells that cover the long range.

## 2. Background: what was found (Yukawa campaign, 6 Dec 2026)

Source: `~/Dropbox/tex/SBvsPalaia/resumen_SSP_Yukawa_20261206.pdf`
(written by another session/team; the underlying reports `s1_ssp_yuk.md`,
`s2_sesgo_H_r1.md`, `s2_md_yukawa.md`, `s2_pruebaB_H_r1.md` are **not** on the
cluster — look for them on aquiles).

* Model: campaign2 SSP (same states, seeds, tables, criteria) plus
  U(r)/kT = Â[e^(−κr)/r − e^(−κR_c)/R_c] for r < R_c between A centres only,
  Â = 2.1295σ, κσ = 0.05612, R_c = 6σ (U(σ) = 1.76 kT).
* Reference = LAMMPS MD with the full H (campaign2 protocol). In H r=1 the
  MD stays in small clusters: E_full/N = −10.98, ⟨n⟩_w ≈ 13.3, n_max ≈ 50,
  saturation 0.4545, capping 0.172 (tail of 8880–10360 τ).
* **Variant A** (current hybrid MC of 2.10.1: 500 short-range sweeps + one HMC
  step of 500 LAMMPS steps with the full H, accepted with e^(−βΔH)) is
  **biased toward U_short**: it keeps aggregating from the gas, the drop never
  dissolves; full-H MD started from its configurations relaxes back to the MD
  state (⟨n⟩_w 96 → 16, 5545 → 22).
* **Variant B** (exact MC with the full H, cells of 6.75σ) stays in the MD state
  (E_full/N −10.980 both), but is 14–44× slower per move and has ~20× fewer
  moves per particle and sweep.

## 3. Diagnosis (agreed with Enrique, 7 Dec)

The hybrid alternates two kernels with **different** invariant distributions:
the sweeps (`Subsweep_Energy_CUDA.cuf`, e.g. line 2231
`prob = exp(-beta*de1)` with the short-range energy) leave e^(−βU_short)
invariant; the HMC step (`lammps_hmc_wrapper.cuf`, lines ~696–712,
`exp(-(E_final - E_initial)/temp)`) leaves e^(−βH) invariant. Their composition
samples neither. The HMC acceptance only judges its own MD trajectory; the
sweeps are never re-weighted by the long-range energy they changed — it is not
a corrector of the sweeps.

Toy model (one slow coordinate, full-H mean m, short-range mean 0; per cycle
MD keeps a fraction b of the deviation from m, sweeps keep a fraction a of the
deviation from 0): stationary value after the sweeps
x* = m·a(1−b)/(1−ab), bias (1−a)/(1−ab). Measured: a ≈ 0.03–0.08 (sweeps undo
92–97 % of each MD decrease), b ≈ 1 (0.117 τ of MD vs 10²–10³ τ structural
relaxation). **Lengthening the LAMMPS segment reduces but never removes the
bias**; reducing the sweeps per cycle helps more.

Note: without a long-range term (campaign2, U_long = 0) both kernels target the
same distribution and the existing hybrid is exact.

## 4. Proposed implementation: "option C" (nested / multiple-time-step MC)

The predictor–corrector idea done exactly (Hetényi, Bernacki & Berne,
J. Chem. Phys. 117, 8203 (2002), doi:10.1063/1.1512645; Bernacki, Hetényi &
Berne, JCP 121, 44 (2004); Gelb, JCP 118, 7747 (2003)):

1. Save the configuration X0 (positions, quaternions, cell lists, energies) and
   U_long(X0).
2. **Predictor:** run a block of n_b short-range sweeps (checkerboard + AVBMC)
   with U_short only.
3. **Corrector:** compute U_long(X1); accept the whole block with
   min(1, exp(−β[U_long(X1) − U_long(X0)])); if rejected, restore X0 exactly.
4. Optionally keep the HMC step with the full H: once the sweeps sample e^(−βH)
   it is an exact **collective move** (cluster diffusion/coalescence), which
   single-particle MC lacks. Its trajectory length then only affects efficiency.

Requirements for exactness (the inner block must satisfy detailed balance
with respect to U_short):
* random (or palindromic) order of checkerboard sub-lattices and random cell
  shifts inside the block — check `MCsweep_Checkerboard.cuf`, `Shift_Cells.cuf`;
* **fixed** maximum displacement / rotation inside production blocks — the
  auto-adjust in `Main.cuf` (~lines 441–522) must be disabled or confined to
  equilibration;
* AVBMC only in its corrected form (≥ 2.10.1), with its acceptance using U_short
  inside the block;
* restore must reset everything that defines the state (device arrays, cell
  occupancy, energies, AVBMC graph caches).

Practical issue — acceptance: ≈ exp(−β²σ²/2), σ² = variance of ΔU_long over a
block, which grows with block length and N. **Measure first** (cheap
diagnostic, no code change to the acceptance): run plain short-range sweeps and
record ΔU_long per block for n_b = 1, 2, 5, 10, 50 sweeps (and per
checkerboard sub-sweep if needed) in H r=1 (N = 6400, N_A = 3200). Choose the
largest block with acceptance ≳ 0.3. U_long only involves A–A pairs within 6σ:
an O(N_A) cell-list or even O(N_A²) GPU sum per block is cheap compared with
a sweep.

## 5. Validation plan

1. Â = 0: acceptance must be exactly 1 and trajectories identical to plain MC
   (same seed).
2. Detailed-balance check on a tiny system (few particles, exact Boltzmann
   histogram of a pair distance / energy), in the spirit of
   `test_cases/avbmc_detailed_balance` and `test_cases/avbmc_db`.
3. H r=1 from the final MD state and from the gas: option C must reproduce the
   MD / variant-B values of §2 within the campaign2 tolerances (energy within
   0.1 kT/particle, ⟨n⟩_w and n_max within 25 %, slope < 0.05 kT per 10⁵ sweeps).
4. Report acceptance vs block length and cost per equivalent sweep vs variant B.

## 6. Working rules (keep)

* Workflow (`~/.claude/CLAUDE.md`): Claude plans and reviews, **Codex
  implements** non-trivial code (`codex:codex-rescue`), Claude verifies.
* **`submission_flat/` is the CPC submission and must stay synchronized** with
  `src/`, Changelog, README, INSTALL, LICENSE, utils and examples/README in the
  same commit: copy `.cuf` (except `test_*.cuf`); three-way merge README,
  INSTALL, Makefile, EXAMPLES_README (they keep flat-layout edits); test-build
  a scratch copy with `make v4`.
* Releases: Changelog entry, version strings in `README.md` ("Current
  release"), `src/Main.cuf` banner, `src/netcdf_trajectory.cuf`
  `programVersion`; tag `vX.Y.Z`; push only when Enrique asks.
* Do not touch other sessions' jobs/files (C12MIM: `~/Trabajo/C12MIM`).

## 7. Other state at hand-off

* **SB vs Palaia campaign: closed.** Manuscript (JCP) final in
  `~/Dropbox/tex/SBvsPalaia` (`main.tex`, `supplementary.tex`, compiled PDFs;
  backups in `~/backups/` on the cluster). Only remaining TODO: final figure
  style. Campaign data: `/sif/users/e.lomba/3Dpatchy-clusters/campaign{2,3}`.
* Cluster: GPU nodes ladon27–29 went down 2026-12-06 23:18 and were still down
  on 7 Dec; `trj_analysis` (v4 build) does not run on older nodes.
* MC_Checkerboard: local stash `pre-2026-12-07 local changes` on the cluster
  checkout only holds superseded material (full patch in
  `~/backups/MCCB_uncommitted_20261207_1135.patch`); can be dropped.
* The NpT Jacobian fix of 2.10.2 was compiled but not run (no v4 GPU); a small
  HS/LJ NpT check on aquiles would close it.
