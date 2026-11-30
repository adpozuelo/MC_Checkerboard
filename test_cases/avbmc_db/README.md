# 3D AVBMC detailed-balance probe

Run from the repository root with Python 3 and NVIDIA HPC SDK.

```sh
./test_cases/avbmc_db/run.sh 0 1
./test_cases/avbmc_db/run.sh 500000 16
```

The first command runs the deterministic and randomized checks. The second also
runs 16 independent host chains per mode, with 500,000 production steps and
100,000 burn-in steps per chain. Chain mode 0 is local Metropolis, mode 1 is
AVBMC with one Rosenbluth trial, and mode 2 is AVBMC with five trials. Both
AVBMC modes use one AVBMC attempt per step. Set `NVFORTRAN` to the compiler
path if needed. Temporary build products are created and removed here.

The runner builds copies of the production AVBMC module with the repository's
working precision. It uses the real selection, graph, weight, and acceptance
routines. The probe controls draws for the pointwise checks and records the
values immediately before acceptance. It evaluates shifted, truncated
Lennard-Jones energy independently with cutoff 1.6 and replaces the CUDA and
checkerboard calls with host routines. The reference rebuilds the minimum-image
graph and source sets independently and evaluates each proposal route in both
directions. The corrected copies also cover a lower component threshold to
exercise kernel 2 asymmetry weighting, type and mask restrictions, and states
at or next to the radial cutoffs.

## Reproduced failure

Fortran defaults an assumed-shape dummy declared `coords(:)` to lower bound 1.
The production arrays start at 0, and the AVBMC routines use zero-based particle
offsets. In `avbmc_relocate_graph` this supplies shifted coordinates for the
unchanged endpoints, sometimes reading outside the array. Classification and
validation use the same indexing convention. With bias 4, the incorrect
graph changes the discrete reverse proposal probability. With bias 0 the
graph still differs, while all of its proposal weights are 1.

In the deterministic kernel-1 witness, particle 1 moves to 1.33 from target
particle 2. The original graph update misses their bond and gives target 2
reverse probability 1/4 instead of 5/12. The code reports a discrete proposal
ratio of 3 instead of 5 and acceptance of 0.337888 instead of 0.563147. The
forward and reverse fluxes divided by the old state's Boltzmann density are
0.000497931 and 0.000829885. With the corrected dummy bounds, both are
0.000829885. Summing both kernels, the original forward flux is 75% of the
reverse flux.

NVHPC 25.9 reported 22,892 graph mismatches in 42,011 randomized graph
comparisons for the original code at the LJ4 settings. With bias 4, 13,386
of 38,424 paired flux checks failed. With bias 0, all 38,424 flux checks passed.
The corrected bias-4 build passed 99,525 graph checks and 91,104 paired flux
checks across the four suites. Its maximum relative proposal-ratio error was
`3.13e-16` and its maximum absolute log-flux error was
`2.87e-6`.

`PROBE_OPT=-Mbounds ./test_cases/avbmc_db/run.sh 0 1` traps the original
code's subscript 0 on a dummy whose lower bound is 1.

## Host chain comparison

The table gives the mean fraction of particles in size-2 components. Across
the mean energy and all four component fractions, the corrected bias-4 chains
were within 1.0 combined replica standard error of plain Metropolis.

| Variant | K = 1 | K = 5 |
| --- | ---: | ---: |
| Plain Metropolis | 0.175866 | |
| Original, bias 4 | 0.167300 | 0.154614 |
| Original, bias 0 | 0.179126 | 0.178308 |
| Corrected, bias 4 | 0.178138 | 0.177629 |
| Corrected, bias 0 | 0.178699 | 0.178011 |
