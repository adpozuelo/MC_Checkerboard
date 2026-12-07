#!/usr/bin/env python3
"""Independent ideal-gas check for the two cluster-biased proposal kernels.

The reference uses one position trial (K=1), so the only nontrivial Metropolis
factor is the exact forward/reverse target and source selection probability.
"""
import argparse
from math import comb
import numpy as np
from scipy.stats import chi2

from avbmc_reference import L, N, RBIND, VIN, VOUT, inside, trial

RCL = 1.25
THRESHOLD = 6
ASYM_THRESHOLD = 0.5
BIAS = 4.0
P_IN = 0.5


def geometry(pos):
    delta = pos[:, None, :] - pos[None, :, :]
    delta -= L * np.rint(delta / L)
    distance = np.linalg.norm(delta, axis=2)
    edges = (distance < RCL) & (distance > 0)
    count = edges.sum(axis=1)
    size = np.ones(N, dtype=int)
    seen = np.zeros(N, dtype=bool)
    for root in range(N):
        if seen[root]:
            continue
        component = [root]
        seen[root] = True
        for i in component:
            for j in np.flatnonzero(edges[i]):
                if not seen[j]:
                    component.append(j)
                    seen[j] = True
        size[component] = len(component)
    unit = np.divide(delta, distance[:, :, None], out=np.zeros_like(delta), where=distance[:, :, None] > 0)
    summed = (unit * edges[:, :, None]).sum(axis=1)
    asym = np.divide(np.linalg.norm(summed, axis=1), count, out=np.zeros(N), where=count > 0)
    return size, asym


def weights(geom, kernel):
    size, asym = geom
    small = (size >= 2) & (size <= THRESHOLD)
    surface = (size > THRESHOLD) & (asym >= ASYM_THRESHOLD)
    favored = small if kernel == 0 else surface
    target = 1.0 + BIAS * favored
    source_in = 1.0 + BIAS * (size == 1)
    source_out = 1.0 + BIAS * favored
    return target, source_in, source_out


def step(pos, rng, invert_prefactors=False):
    kernel = int(rng.integers(2))
    tx, ix, ox = weights(geometry(pos), kernel)
    t = rng.choice(N, p=tx / tx.sum())
    inward = rng.random() < P_IN
    candidates = np.arange(N)[np.arange(N) != t]
    near = np.array([j for j in candidates if inside(pos[j], pos[t])], dtype=int)
    far = np.array([j for j in candidates if not inside(pos[j], pos[t])], dtype=int)
    source = far if inward else near
    if not len(source):
        return kernel, False, bool(np.any(tx > 1))
    sx = ix if inward else ox
    j = rng.choice(source, p=sx[source] / sx[source].sum())
    proposed = pos.copy()
    proposed[j] = trial(rng, pos[t], inward)
    ty, iy, oy = weights(geometry(proposed), kernel)
    reverse = np.r_[near, j] if inward else np.r_[far, j]
    sy = oy if inward else iy
    direction_volume = VIN / VOUT if inward else VOUT / VIN
    if invert_prefactors:
        direction_volume = 1.0 / direction_volume
    direction_probability = (1 - P_IN) / P_IN if inward else P_IN / (1 - P_IN)
    ratio = direction_probability * direction_volume * (ty[t] / ty.sum()) / (tx[t] / tx.sum())
    ratio *= (sy[j] / sy[reverse].sum()) / (sx[j] / sx[source].sum())
    accepted = rng.random() < min(1.0, ratio)
    if accepted:
        pos[j] = proposed[j]
    return kernel, accepted, bool(np.any(tx > 1))


def run(steps, seed, invert_prefactors=False):
    rng = np.random.default_rng(seed)
    pos = rng.random((N, 3)) * L
    counts = []
    attempts = np.zeros(2, dtype=int)
    accepted = np.zeros(2, dtype=int)
    favored = np.zeros(2, dtype=int)
    for k in range(steps):
        kernel, ok, has_favored = step(pos, rng, invert_prefactors)
        attempts[kernel] += 1
        accepted[kernel] += ok
        favored[kernel] += has_favored
        if k >= steps // 4 and k % 100 == 0:
            counts.append(sum(inside(pos[j], pos[0]) for j in range(1, N)))
    counts = np.asarray(counts)
    p = VIN / L**3
    expected = np.array([comb(N - 1, k) * p**k * (1 - p)**(N - 1 - k) for k in range(N)])
    observed = np.bincount(counts, minlength=N)
    bins = np.r_[observed[:3], observed[3:].sum()]
    probs = np.r_[expected[:3], expected[3:].sum()]
    chi = np.sum((bins - len(counts) * probs)**2 / (len(counts) * probs))
    print(f"samples={len(counts)} mean_Nin={counts.mean():.5f} exact={((N-1)*p):.5f}")
    print(f"chi2_p={chi2.sf(chi, 3):.5f} attempts={attempts.tolist()} acceptance={(accepted/attempts).tolist()} favored={(favored/attempts).tolist()}")
    if abs(counts.mean() - (N - 1) * p) > 0.12:
        raise SystemExit("Ideal-gas mean outside tolerance")
    if chi2.sf(chi, 3) < 0.001:
        raise SystemExit("Ideal-gas count distribution outside tolerance")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--steps", type=int, default=200000)
    parser.add_argument("--seed", type=int, default=20261109)
    parser.add_argument("--rcl", type=float, default=RCL)
    parser.add_argument("--threshold", type=int, default=THRESHOLD)
    parser.add_argument("--p-in", type=float, default=P_IN)
    parser.add_argument("--invert-prefactors", action="store_true")
    args = parser.parse_args()
    if not 0 < args.p_in < 1:
        parser.error("--p-in must be strictly between zero and one")
    RCL, THRESHOLD, P_IN = args.rcl, args.threshold, args.p_in
    run(args.steps, args.seed, args.invert_prefactors)
