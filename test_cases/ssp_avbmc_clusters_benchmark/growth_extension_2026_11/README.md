# SSP longer runs and independent 1:1 starts, November 2026

At 100,000 sweeps, the 1:1 AVBMC-40 run was still growing: mean A per
qualifying A–B bonded cluster increased from 20.59 at 90,000 sweeps to
23.13 at 100,000. Its plain control was 17.84 at 100,000. The 1:2 runs had
smaller differences. This campaign extends the original trajectories and
checks whether the 1:1 result persists across independent dispersed starts.

Array job **103593** on `gpu_v4_long` uses one RTX PRO 4500 Blackwell GPU per
task and a 12-hour task limit. The array allows two simultaneous tasks.
The nine indices are:

| Indices | Cases | Start | Additional sweeps | End |
| --- | --- | ---: | ---: | ---: |
| 0–1 | 1:1 plain and AVBMC-40 continuation | 100,000 | 200,000 | 300,000 |
| 2–4 | 1:2 plain, AVBMC-20, AVBMC-40 continuation | 100,000 | 100,000 | 200,000 |
| 5–6 | Fresh 1:1 plain and AVBMC-40, initial seed 72696 | 0 | 100,000 | 100,000 |
| 7–8 | Fresh 1:1 plain and AVBMC-40, initial seed 72697 | 0 | 100,000 | 100,000 |

The continuation cases copy the 100,000-sweep restart state and use a new
random stream: seed 356 for 1:1 and 355 for 1:2. The two new 1:1 states have
independent random positions, orientations, and species assignments, each
with 2,842 A and 2,842 B at `L=74.95470516`, `T*=0.154`, and total density
`rho*=0.0134976253`. Their minimum periodic center separations are 1.0008
and 1.0047 sigma. Each has five initial A–B patch bonds and no component
containing more than one A. Within each pair, plain and AVBMC share the same
start and MC seed (456 or 457). AVBMC uses 40 attempts per invocation,
radius 3.75, and full A–B proposal clusters.

All cases use the pinned binary in
`../ratio_1to2_radius_2026_11/binary.sha256`. `analyze.py` reports A counts
and total A+B counts per qualifying patch-bonded component, as well as sizes
of the geometric A+B components used by AVBMC (`rcl=1.3`). Continuation
sweep numbers are absolute. The trajectory and checkpoint files remain
separate from their source runs.

To prioritize this array, 114 other jobs whose pending reason was
`Dependency` were put on temporary user hold. Their IDs are recorded in
`held_dependency_jobs_for_103593.txt`. The SSP array itself remains eligible.
Cleanup job **103596** will release any recorded jobs
still in `JobHeldUser` state after all nine array tasks finish; it will write
`released_dependency_jobs_for_103593.txt`.

## Interim status, 11 November 2026

The 1:1 plain continuation completed to 300,000 sweeps. Its mean A count per
qualifying bonded cluster was 20.447, with largest A cluster 240. The 1:1
AVBMC-40 continuation reached sweep 299,260, then stopped with
`AVBMC: graph update mismatch`; its saved trajectory has 398 readable frames
through sweep 299,000. At that frame, the mean was 29.800 and the largest A
cluster held 365 A. The last valid checkpoint is at 295,000 sweeps. Recovery
job 103673 resumed that checkpoint for the remaining 5,000 sweeps with seed
357 and completed successfully. It used the same pinned binary; the cause of
the graph inconsistency is not yet established. Release job 103596 waits for
array 103593, recovery job 103673, and diagnostic job 103677.
The recovered 300,000-sweep frame has mean A per qualifying cluster 36.377
and largest A cluster 362. Its last 5,000 sweeps follow a new RNG stream,
so they are a continuation from the checkpoint, not the lost original path.

The 1:2 plain and AVBMC-20 continuations completed to 200,000 sweeps. Their
final mean A counts were 16.934 and 18.631; largest A clusters were 137 and
200. The 1:2 AVBMC-40 continuation and the independent 1:1 seed pairs were
still running or queued at this status check. All figures remain single-seed
or interim comparisons until the replicate trajectories are analyzed.

The added A+B measurements at the last available saved frame are:

| Composition | Moves | Sweep | Mean A+B per qualifying bonded cluster | Largest bonded A+B cluster | Mean A+B per nonsingleton AVBMC component | Largest AVBMC component |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1:1 | Plain | 300,000 | 40.854 | 483 | 203.615 | 619 |
| 1:1 | AVBMC-40 | 299,000 | 59.453 | 714 | 318.059 | 912 |
| 1:1 | AVBMC-40, recovered path | 300,000 | 72.951 | 720 | 385.714 | 905 |
| 1:2 | Plain | 200,000 | 40.912 | 329 | 192.148 | 512 |
| 1:2 | AVBMC-20 | 200,000 | 45.952 | 513 | 291.444 | 795 |

The bonded measures require at least two A and two B particles per component.
The AVBMC measure is instead the largest component of the center-distance
graph containing both species, including contacts without a patch bond. Its
component size is the quantity used in the AVBMC kernel weights. The recovered
1:1 path uses a new RNG stream after sweep 295,000 and is listed separately.

The independent seed-72696 plain control has since completed 100,000 sweeps
and was analyzed with the same measures: mean A per qualifying bonded cluster
17.866, mean total A+B 35.589, largest bonded A+B cluster 277, and largest
AVBMC geometric component 379. Its paired AVBMC-40 run is still in progress;
this control alone cannot establish the independent-pair comparison.

## Graph diagnostic instrumentation

The source now records the MC sweep, AVBMC trial, kernel, move direction,
target, moved particle, and failing node when a graph update count differs
from the actual adjacency entries. It also prints both old adjacency lists,
the edge multiplicity in each direction, old and proposed pair distances,
and distance from the `rcl=1.3` cutoff before stopping with a nonzero exit.
Set `MCCB_AVBMC_GRAPH_CHECK=1` to additionally validate offset bounds,
neighbor IDs, duplicate entries, masked nodes, and reciprocal edges on every
imported graph and after each accepted AVBMC move. The full validation is
off by default because it scans all edges repeatedly.

An isolated v4 diagnostic binary was built at
`../../../bin/avbmc_graph_diag/MCCB-gpu-v4`; the pinned binary used by the
benchmark array was not changed. Job 103677 ran 100 sweeps from the preserved
295,000-sweep checkpoint with full validation enabled and completed normally.
The original mismatch has not been reproduced by these short continuations;
the new diagnostics are available if it recurs.

## Completed array and independent pairs, 12 November 2026

Array 103593 finished on 11 November at 19:50 CET. Eight tasks completed;
the original 1:1 AVBMC-40 continuation is the one failed task described
above. Both new independent 1:1 pairs completed normally. At 100,000 sweeps:

| 1:1 initial state | Moves | Mean A per qualifying bonded cluster | Mean total A+B per qualifying bonded cluster | Largest bonded A+B cluster | Largest AVBMC geometric component | Elapsed |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Original | Plain | 17.843 | 35.504 | 271 | 371 | 3:35:45 |
| Original | AVBMC-40 | 23.133 | 45.733 | 350 | 488 | 3:45:53 |
| Seed 72696 | Plain | 17.866 | 35.589 | 277 | 379 | 3:30:11 |
| Seed 72696 | AVBMC-40 | 26.744 | 54.013 | 312 | 402 | 3:47:42 |
| Seed 72697 | Plain | 16.314 | 32.331 | 223 | 346 | 3:31:03 |
| Seed 72697 | AVBMC-40 | 20.762 | 41.574 | 555 | 716 | 3:45:00 |

AVBMC-40 had larger mean total bonded clusters in all three matched 1:1
pairs: 29%, 52%, and 29% at the final frame. The corresponding means over
sweeps 90,000–100,000 were larger by 28%, 40%, and 34%. AVBMC elapsed times
were about 5–8% longer. These are three paired starting configurations, not
an estimate of a universal speedup or a demonstrated equilibrium state.

The 1:2 AVBMC-40 continuation also completed 200,000 sweeps. Its final
mean total A+B per qualifying bonded cluster was 53.556, versus 40.912 for
plain and 45.952 for AVBMC-20. Its largest AVBMC geometric component was
976 particles, versus 512 plain and 795 AVBMC-20. Over the last 10,000
sweeps, mean total bonded-cluster sizes were 40.30 plain, 46.36 AVBMC-20,
and 51.17 AVBMC-40.

Release job 103596 completed and logged 114 release commands, but a queue
check on 12 November still found 111 user jobs in `JobHeldUser`. A test
release succeeded, then a second release of the 110 recorded jobs still held was
performed; `released_dependency_jobs_retry_2026_11_12.txt` records them.
A final queue check found **zero** of the recorded temporary holds remaining.

## Checkpoint reruns submitted, 12 November 2026

Job array **103775** reruns the failed 1:1 AVBMC calculation in two isolated
directories with the original pinned executable:

| Task | Starting checkpoint | Steps to run | Seed | Purpose |
| --- | ---: | ---: | ---: | --- |
| 0 | 295,000 | 5,000 | 356 | Check whether the failure recurs from the last saved state |
| 1 | 100,000 | 200,000 | 356 | Replay the complete failed continuation |

`prepare_replay.py` preserved the source checkpoints and verified that the
full replay's `datos.nml` is byte-identical to the original failed run's
input. The 295,000-sweep checkpoint does not include the RNG state, so task 0
cannot reproduce the exact original sequence. Task 1 restarts from the same
100,000-sweep checkpoint and seed as the original continuation. Both tasks
were queued on `gpu_v4_long` and initially waited on the per-user GPU quota
(`QOSMaxGRESPerUser`). Their outputs will be analyzed separately from the
existing failed and recovered trajectories.

Dependent CPU job **103776** will run `postprocess_replay.py` after the array
exits, even if a task fails. It will write `replay_results.md` with completion
markers, any graph mismatch, last analyzed sweep, and the A+B cluster sizes.
At submission, three other user GPU jobs occupied the per-user quota, so the
replays had no guaranteed start time; holding queued dependency jobs cannot
free a GPU already in use.

Seven other jobs whose pending reason was `Dependency` were placed on user
hold on 12 November; their IDs are in
`held_dependency_jobs_for_replay_2026_11_12.txt`. Replay jobs 103775 and
103776 were excluded. **No automatic release job was submitted** for these
holds; the user will release them manually after the relevant runs finish.

`plot_completed_benchmarks.py` generates `avbmc_completed_aggregation.pdf`
from the completed 1:1 paired runs and 1:2 trajectories. The 1:1 panels show
each of three independent starts as thin lines and their mean as a thick line.
The 1:2 panels show one trajectory per method, with a 5,500-sweep moving
average over the raw curve. Bonded-cluster means require at least two A and
two B; the AVBMC component size uses all A+B center-distance contacts within
`rcl=1.3`. The figure is prepared for manuscript review after the checkpoint
reruns have been assessed.

## Checkpoint replay outcome, 13 November 2026

Array 103775 and analysis job 103776 have finished. The retry from the
295,000-sweep checkpoint completed to 300,000 sweeps with no graph mismatch.
Because the checkpoint lacks the RNG state, this is a new stochastic path.
The full replay from the original 100,000-sweep checkpoint, using the same
seed and pinned executable, failed again near sweep 299,260 with
`AVBMC: graph update mismatch`. Its `trajectory.nc`, `scaffold_clusters.csv`,
`run-data.dat`, `avbmc_diagnostics.csv`, `data.restart`, and
`input-restart.nml` are byte-for-byte identical to the first failed run.
This establishes a deterministic reproduction from the original input.
`replay_results.md` records both outcomes and their final analyzed clusters.

Instrumented replay job **103947** was submitted on `gpu_v4_long` from the
same 100,000-sweep checkpoint and input. It uses the diagnostic v4 binary with
detailed graph-update error reporting and started on `ladon29`. The manuscript
figure excludes the failed 300,000-sweep trajectory; only completed 1:1
100,000-sweep pairs and 1:2 200,000-sweep runs are included. The graph bug
must be diagnosed before treating the code and longer-run conclusions as final.

The instrumented replay 103947 failed at **sweep 299,265, trial 6** with the
same graph-update mismatch. At that point, particle 4359's adjacency row
contained particle 2267, but particle 2267's row did not contain 4359.
Their current minimum-image separation was 7.934, far beyond `rcl=1.3`.
The mismatch occurred while constructing a proposed graph, before accepting
that proposal. This establishes that the graph was already inconsistent at
that attempt; the log alone does not show whether the bad edge entered during
the GPU neighbor search or an earlier accepted AVBMC graph update. The run
used the original input and an instrumented binary with full per-move graph
validation disabled, so a targeted import/update validation is the next
diagnostic step. It does not demonstrate that a restart itself caused the
failure.

On 14 November, diagnostic job 103947 had failed at sweep **299,265**, AVBMC
trial 6. The detailed log identifies target 4657, moved particle 4359, and
node 2267. The old graph contains edge 4359→2267 but not its reverse, and
their current separation is 7.934 while `rcl=1.3`. This is a genuine stale or
corrupted graph entry, far from a cutoff-rounding ambiguity. The log does not
show when that edge was introduced.

An optional `MCCB_AVBMC_GRAPH_CHECK_FROM_STEP` setting was added to
`src/mod_avbmc.cuf`, allowing full graph validation only from a chosen sweep.
Isolated binary `bin/avbmc_graph_targeted/MCCB-gpu-v4` was built from that
source. Job 104014 replays the same 100,000-sweep checkpoint and seed, checking
graph import and every accepted AVBMC update beginning at sweep 299,260.
Its purpose is to distinguish an invalid GPU neighbor graph on import from
corruption during an accepted AVBMC update. A first submission, 104013,
exited before running the simulation because the checksum file had a relative
path; that setup error was corrected before submitting 104014.

Job 104014 finished on 14 November at 20:26 CET after 7:52:32, exiting at
sweep 299,265. The validation failed at AVBMC trial 0, immediately after
importing the graph produced by `run_cluster_analysis`, before any AVBMC
proposal in that call. The imported graph contains 4359→2267 without the
reverse edge; the particles are 7.934 apart with `rcl=1.3`. Validation at
AVBMC imports and after accepted updates was enabled from sweep 299,260.
Thus the failure is already present on import at 299,265; the exact cause
requires comparing the GPU neighbor graph with an independent distance graph
and checking the cell list/particle lookup at that sweep.

On 17 November, `src/mod_clusters.cuf` was instrumented behind the existing
late-stage graph-check setting. It checks that the cell list contains each
particle exactly once, records how many adjacency entries the GPU fill kernel
actually writes for every row, compares that count with the GPU count pass,
and independently recomputes neighbor counts and edge distances on the CPU.
The isolated binary is `bin/avbmc_graph_cpu_probe/MCCB-gpu-v4`. Exact-input
replay job **104251** began on `ladon29` at 19:46 CET, with checks starting
at sweep 299,260. The first failed check should identify which construction
stage needs repair.

Job 104251 failed at sweep 299,265 on 18 November at 04:08 CET. Its first
failed check was the independent CPU distance count for particle 4359: the
CPU found 2 neighbors, while both GPU passes found 3 and the GPU row was
`448, 5664, 2267`. The cell-list permutation check passed. Thus this is not
a discrepancy between the GPU count and fill kernels, nor a missing or
duplicated particle ID in the host cell list. The remaining suspects are the
GPU particle-to-cell lookup, periodic cell-image mapping, or the coordinates
seen by the GPU neighbor search. Further diagnostics will dump those inputs
for the failing row before any algorithm change is made.

The follow-up isolated binary `bin/avbmc_graph_cell_probe/MCCB-gpu-v4` also
checks the GPU particle-to-cell lookup and device cell map against the host
arrays. On a CPU/GPU discrepancy it reports cell indices, slots, cell-relative
coordinates, and all mapped periodic images for each listed neighbor. Exact
replay job **104254** started on `ladon29` at 07:54 CET on 18 November.

Job 104254 finished at 15:39 CET on 18 November and reproduced the mismatch
at sweep 299,265. The GPU lookup and device cell map matched the host arrays.
For edge 4359→2267, the GPU cell-image distance printed as `1.300000`
at `rcl=1.3`. This points to cutoff rounding: the GPU's cell-relative
distance can classify a boundary contact differently from the direct
minimum-image calculation used by AVBMC graph updates. The stale edge was
later exposed after particle 4359 moved away.

`src/mod_clusters.cuf` now uses a small GPU search envelope and canonicalizes
candidate edges on the host with AVBMC's strict minimum-image predicate. It
adds both directions of every accepted pair, ensuring a reciprocal graph.
The change is in isolated binary `bin/avbmc_graph_fix_probe/MCCB-gpu-v4`;
production binaries have not been replaced. Exact-input verification replay
job **104487** started on `ladon29` at 08:42 CET on 19 November. A successful
300,000-sweep completion is still needed before treating the fix as verified.

Job 104487 completed successfully at 16:32 CET on 19 November (7:50:22,
exit code 0). It passed sweep 299,265 and reached 300,000 sweeps with no
graph-validation failure in the interval beginning at 299,260. The final GPU
energy agreed with the accumulated energy, with reported drift `0.0000E+00`.
This verifies the candidate fix on the formerly failing full replay. The
standard `bin/MCCB-gpu-v4` has not been rebuilt while other jobs run, so
those jobs still use their original binary and are separate from this
verification result.

A separate zero-epsilon GPU regression, job **104694**, completed on
19 November in 14 seconds with graph validation enabled from the first
sweep. Its 500-frame mean binding-sphere occupancy was 2.71405 versus the
near-ideal reference 2.64732, within the established 0.15 tolerance.
No graph check failed. This supports the graph correction in a second,
low-density regime; it does not replace the need for production benchmark
replicas with the corrected binary.
