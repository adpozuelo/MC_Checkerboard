"""Generate SSP inputs and compare equilibrium means across independent chains."""

import argparse
import itertools
import math
from pathlib import Path
import random
import re
from statistics import mean, stdev
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "longrange_option_c"))
from prepare import configuration, override

import os
STEPS = int(os.environ.get("HMC_TEST_STEPS", 3600))
BURN_IN = 1200
SAMPLE_EVERY = 20
_SEEDS = (82711, 90851, 101429, 120017, 141023, 160073)
# HMC_TEST_SEEDS=N appends deterministic extra seeds for a more powerful comparison
SEEDS = _SEEDS + tuple(31337 + 7919*k for k in range(max(0, int(os.environ.get("HMC_TEST_SEEDS", 6)) - len(_SEEDS))))
MODES = ("mc", "mb", "legacy")
LR = """&LongRange_Params
 long_range=.true., lr_mode='correct', n_block=1,
 yuk_types=0, yuk_A=2.1295, yuk_kappa=0.05612, yuk_rc=6.0
/
"""


def state(seed):
    rng = random.Random(seed)
    edge = 12.6
    basis = [(0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]
    points = [
        tuple((i + b + 0.25) * edge / 4 + rng.uniform(-0.15, 0.15) for i, b in zip(cell, offset))
        for cell, offset in itertools.product(itertools.product(range(4), repeat=3), basis)
    ]
    rng.shuffle(points)
    return edge, points


def prepare(root, controls):
    base = (HERE.parents[1] / "examples/HMC/datos_ssp_hmc.nml").read_text()
    shared = dict(
        Nmove=12, data_file="'data.atoms'", Ecpu_check=".false.", traj_format="'plain'",
        Nmd=12, Nmd_hmc=12, hmax=0.20, omax=0.45,
        displ_update=".false.", use_gpu=".false.", temp0=0.18, temp1=0.18,
        cluster_types="-1", rcl=1.35, minPts=3,
    )

    def write(name, settings, lr, flag=None):
        path = root / name
        path.mkdir()
        cadence = 0 if settings["lammps"] == ".false." else 7
        text = override(base, Nmc_hmc=cadence, hmc_freq=cadence, **shared, **settings)
        if flag is not None:
            text = text.replace("&Lammps_Params\n", f"&Lammps_Params\n  hmc_mb_velocities={flag},\n")
        if lr:
            text += "\n" + LR
        # The source contains two entries on the cluster_types line.
        text = re.sub(r"(cluster_types=-1),\s*3,", r"\1,", text)
        (path / "input.nml").write_text(text)
        configuration(path / "data.atoms", *state(settings["seed"]), patchy=True)

    if controls:
        settings = dict(
            istep_fin=40, Neq=0, Nsave=5, Ndump=5, Nrestart=40,
            ncluster=0, imovie=".true.", seed=SEEDS[0], lammps=".false.",
        )
        for kind in ("short", "yukawa"):
            for binary in ("baseline", "new"):
                write(f"{kind}-{binary}", settings, kind == "yukawa")
        return

    for arm, mode in enumerate(MODES):
        for replicate, seed in enumerate(SEEDS):
            settings = dict(
                lammps=".false." if mode == "mc" else ".true.",
                istep_fin=STEPS-BURN_IN, Neq=BURN_IN, Nsave=SAMPLE_EVERY, ncluster=SAMPLE_EVERY,
                Ndump=STEPS, Nrestart=STEPS, imovie=".false.", seed=seed+100000*arm,
            )
            flag = {"mc": None, "mb": ".true.", "legacy": ".false."}[mode]
            write(f"{mode}-{replicate}", settings, True, flag)


def observations(path):
    log = (path / "run.log").read_text()
    hmc_enabled = path.name.startswith(("mb-", "legacy-"))
    if hmc_enabled and "] ACCEPTED" not in log:
        raise ValueError(f"{path.name} did not accept any HMC proposals")
    if not hmc_enabled and "[HMC Step" in log:
        raise ValueError(f"{path.name} unexpectedly ran HMC")
    energy = {
        int(step): float(value)
        for step, value in re.findall(r"^ LR sample (\d+)\s+(\S+)", log, re.M)
        if int(step) > BURN_IN
    }
    clusters = {}
    for line in (path / "clusevol_mc.dat").read_text().splitlines():
        if line.startswith("#"):
            continue
        step, _, max_size, _, _ = line.split()
        if int(step) > BURN_IN:
            clusters[int(step)] = int(max_size)
    expected_steps = set(range(BURN_IN+SAMPLE_EVERY, STEPS+1, SAMPLE_EVERY))
    if energy.keys() != expected_steps or clusters.keys() != expected_steps:
        raise ValueError(f"{path.name} has incomplete energy or cluster samples")
    return mean(energy.values()), mean(clusters.values())


def compare(root):
    labels = ("total potential energy/N", "largest DBSCAN cluster size")
    results = {}
    for mode in MODES:
        means = [observations(root / f"{mode}-{i}") for i in range(len(SEEDS))]
        results[mode] = [(mean(x), stdev(x)/math.sqrt(len(x))) for x in zip(*means)]
        print(mode, *(f"{label} = {m:.8g} ± {se:.3g}" for label, (m, se) in zip(labels, results[mode])))
    passed = True
    for mode in ("mb", "legacy"):
        for label, (mc, mc_se), (other, other_se) in zip(labels, results["mc"], results[mode]):
            combined_se = math.hypot(mc_se, other_se)
            difference = abs(mc-other)
            relative = difference/combined_se if combined_se else (math.inf if difference else 0.0)
            print(f"{mode} vs mc, {label}: {relative:.3f} combined standard errors")
            if mode == "mb" and relative > 2.0:
                passed = False
    if results["mc"][1][0] <= 1 or results["mb"][1][0] <= 1:
        raise SystemExit("No equilibrium clustering observed")
    if not passed:
        raise SystemExit("MB and MC means differ by more than two combined standard errors")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare-controls", "prepare-ensemble", "compare"))
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    if args.action == "compare":
        compare(args.root)
    else:
        prepare(args.root, controls=args.action == "prepare-controls")
