# Fixed-kernel AVBMC ideal-gas checks (9 November 2026)

The independent Python reference uses nine distinguishable particles in a
periodic box of side 6 and a binding sphere of radius 1.5. With zero energy,
the number of the other eight particles in the sphere of particle 0 must follow
`Binomial(8, 4*pi*1.5**3/(3*6**3))`, with mean 0.5235988. Each run discards its
first quarter and records one configuration per 100 attempts. The `favored`
columns are the fraction of attempts for which at least one target receives
extra weight in the small-cluster and surface kernel, respectively.

| Case | Command options after script name | Samples | Mean inside | Chi-square p | Favored fractions | Result |
|---|---|---:|---:|---:|---|---|
| Small-cluster preference | `--steps 200000 --seed 2101` | 1500 | 0.54133 | 0.22372 | 0.769, 0.00001 | Pass |
| Both kernel preferences | `--steps 200000 --rcl 2.1 --threshold 3 --p-in 0.35 --seed 2102` | 1500 | 0.54600 | 0.36066 | 0.661, 0.785 | Pass |
| Both kernels, IN probability 0.7 | `--steps 150000 --rcl 2.1 --threshold 3 --p-in 0.7 --seed 2104` | 1125 | 0.52711 | 0.99873 | 0.667, 0.783 | Pass |
| Deliberately inverted volume factors | `--steps 50000 --rcl 2.1 --threshold 3 --p-in 0.35 --invert-prefactors --seed 2103` | 375 | 3.44533 | approximately 0 | 0.098, 0.999 | Fails as expected |

Run commands from the repository root with
`python3 test_cases/avbmc_detailed_balance/cluster_mixture_reference.py` followed
by the options in the table. The chi-square p-values are diagnostic because
successive Monte Carlo observations can remain correlated. The strong failure
of the deliberately inverted rule is much larger than the sampling error.

These results check the weighted target/source selection and IN/OUT volume and
direction factors in an independent ideal-gas implementation. The production
Fortran LJ kernels impose a short-range overlap cutoff even when their LJ
strength is zero, so the GPU runtime check in `gpu_zero_epsilon/` is a
near-ideal control rather than this exact binomial test.

The production-code diagnostic below predates the 2.10.1 graph-indexing fix
(see Changelog) and is kept for the record; the Python reference above is
independent of the Fortran code and is unaffected. The production-code
diagnostic on an RTX 3090 (Slurm job 103265) completed
6,000 sweeps with zero energy drift and both IN and OUT moves accepted. Its
500 saved frames gave 2.714 neighbors inside the binding sphere when averaged
over all 80 possible targets, compared with 2.647 for the ideal gas. An
independent global-relocation hard-core calculation with the production
kernel's 0.5 overlap cutoff gave 2.631. The all-target GPU estimate had an
approximate block standard error of 0.042, so this difference is about two
standard errors and does not establish a systematic bias. One fixed target
gave 2.278, but its time series was strongly correlated; averaging all targets
reduces that sampling noise. The GPU simulation itself finished normally.
Slurm marked the job failed because the first analysis script confused reduced
and physical trajectory coordinates; rerunning the corrected script on the
saved trajectory passed. The SSP array was released after this check.
