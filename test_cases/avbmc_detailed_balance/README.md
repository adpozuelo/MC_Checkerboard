# AVBMC detailed-balance reference

Run `python avbmc_reference.py`. The script uses nine particles in a periodic
L=6 box. The ideal case has no interactions; the interacting case has a
hard core at 0.7 and an attractive square well of depth 1 from 0.7 to 1.25,
with kT=1. It saves `summary.json`. The old acceptance factors are also
implemented in their K=1 form (`n_neigh=1`, `nbrd=N_in`,
`nnonassoc=N_out`), so the ideal-gas binomial check can detect their bias.

`avbmc_reference.py` describes the earlier uniform-target, uniform-source
AVBMC-1 baseline and the superseded volume factors. The current Fortran
implementation uses cluster-weighted target and source choices. Its independent
ideal-gas reference is `cluster_mixture_reference.py`: it rebuilds the connected
components and surface measure after every proposed move, calculates the exact
forward and reverse weighted-selection probabilities, and tests the fixed
50:50 mixture of small-cluster and surface kernels against the binomial law.
`--invert-prefactors` deliberately exchanges the IN and OUT volume factors
and should fail. The ideal-gas reference uses K=1; for zero interaction energy,
the K-trial Rosenbluth sums in the Fortran code are both K, so their ratio is 1.
These Python tests validate the acceptance algebra independently. They do not
execute the GPU binary or validate its potential-energy kernels.

Reproducible runs and results are recorded in
`cluster_mixture_ideal_gas_2026-11-09.md`.

See `summary.json` for the measured chi-square and KS p-values. Samples are
thinned and the first quarter of each run is discarded. GPU validation decks
are in the campaign validation v6-v10 directories.
