#!/usr/bin/env python3
"""Generate and check 3D VMMC fixtures with the host probe or a GPU binary."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
import queue
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np


PATCHES = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
REFERENCES = np.roll(PATCHES, 1, axis=0)
PATCH_CUTOFF = 0.4 * 2**(1 / 6)
MODES = ("plain", "only", "vmmc", "both", "avbmc", "avbmc_k1", "avbmc_m1")
SEEDS = tuple(int(x) for x in os.environ.get("MCCB_VMMC_SEEDS", "345,701,2039,8563,16477,27179,39799,63587").split(","))
LABELS = ("LJ4", "TABLE4", "SSP3", "SSP128")
FLOAT = r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][+-]?\d+)?"


def write_table(path, cutoff):
    rmin, count = 0.8, 16001
    shift = 4 * (cutoff**-12 - cutoff**-6)
    with path.open("w") as file:
        file.write(f"# Shifted 12-6 LJ\n\n1_1\nN {count} RSQ {rmin} {cutoff}\n\n")
        for i, rsq in enumerate(np.linspace(rmin**2, cutoff**2, count), 1):
            radius = np.sqrt(rsq)
            energy = 4 * (rsq**-6 - rsq**-3) - shift
            force = 24 * (2 * rsq**-6 - rsq**-3) / radius
            file.write(f"{i} {radius:.14g} {energy:.14g} {force:.14g}\n")


def write_case(directory, model, mode, seed, *, steps, eq=0, interval=10, small_n=4, length=None,
               vmmc_nmoves=0, cadence=1, weak=False, npt=False, explicit_vmmc=True):
    directory.mkdir(parents=True)
    patchy = model in ("LJG", "SSP", "SB")
    cutoff = 1.6
    length = length if length is not None else (12.0 if weak else 7.2 if not patchy else 8.0)
    edges = np.broadcast_to(length, (3,))
    rng = np.random.default_rng(seed)
    if weak:
        grid = np.array(list(np.ndindex(6, 6, 6)))[rng.permutation(216)[:128]]
        positions = (grid + 0.5) * edges / 6 + rng.uniform(-0.08, 0.08, grid.shape)
    else:
        positions = np.array([[0.12, 0.08, 0.15], [1.24, 0.08, 0.15],
                              [0.68, -0.87, 0.35], [0.68, 0.41, -0.86]])[:small_n]
    count = len(positions)
    quats = rng.normal(size=(count, 4))
    quats /= np.linalg.norm(quats, axis=1, keepdims=True)

    trans = 0.12 if model in ("LJ", "TABLE") else 0.35
    temp = 0.35 if model in ("LJ", "TABLE") else 0.9
    vmmc = ".false." if mode == "plain" or mode.startswith("avbmc") else ".true."
    vmmc_input = (f"vmmc={vmmc}, n_vmmc={cadence}, vmmc_nmoves={vmmc_nmoves}, "
                  "vmmc_dmax=0.85, vmmc_rotmax=1.1,") if explicit_vmmc else ""
    avbmc = ".true." if mode == "both" or mode.startswith("avbmc") else ".false."
    np_control = "npt=.true., Nvolf=5, iscale=0, pres=0.04, vmax=0.02,0.02,0.02," if npt else "npt=.false.,"
    potential = ("sigma_tor_jon=0.45, bool_tor=1," if model == "LJG" else
                 "Rc_factor=1.35, Rcp_factor=0.4, sigp_factor=0.15, epsp_factor=0.10," if model == "SSP" else
                 "rc_CSW=0.5," if model == "SB" else
                 "table_file_mc='pot11.dat'," if model == "TABLE" else "")
    text = f"""&Control_Params
  istep_ini=0, istep_fin={steps}, Neq={eq}, Nmove={0 if mode == 'only' else 8},
  Nsave={interval}, Ndump={interval}, Nrestart={steps + eq + 1}, Npart_types=1,
  data_file='data.atoms', Ecpu_check=.true., imovie=.false., traj_format='plain',
  avbmc={avbmc}, ncluster={interval if mode == 'both' or mode.startswith('avbmc') else 0}, rcl=1.35,
  avbmc_rbind=1.5, avbmc_k_trials={1 if mode == 'avbmc_k1' else 5}, avbmc_max_trials={1 if mode == 'avbmc_m1' else 5}, lammps=.false.,
  {vmmc_input}
/
&MC_Params
  hmax={trans / edges[0]}, omax=0.4, temp0={temp}, temp1={temp}, seed={seed},
  {np_control} displ_update=.false., swap_moves=.false.
/
&Potential_Params
  model='{model}', rangepp={cutoff}, sigma_jon_aux=0.65, {potential}
/
"""
    if patchy:
        text += "--- TOPOLOGY AND PATCH GEOMETRY DATA ---\n4\n"
        for patch, ref in zip(PATCHES, REFERENCES):
            fields = "".join(f"{value:12.8f}" for value in (*patch, *ref))
            text += fields + f"   {1:3d}{0.35:12.6f}\n"
        depth = 0.6 if weak else 3.0
        text += "--- VPOT MATRIX ---\n" + ((" ".join([str(depth)] * 4) + "\n") * 4)
    else:
        text += f"--- {'HS' if model == 'HS' else 'LJ'} SIGMA MATRIX ---\n 1.000\n"
    if model == "LJ":
        text += "--- LJ EPSILON MATRIX ---\n 1.000\n"
    (directory / "datos.nml").write_text(text)

    atoms = f"VMMC 3D regression\n\n{count} atoms\n"
    if patchy:
        atoms += f"{count} ellipsoids\n"
    atoms += "1 atom types\n\n"
    atoms += "".join(f"{-edge / 2} {edge / 2} {axis}lo {axis}hi\n" for axis, edge in zip("xyz", edges))
    atoms += f"\nAtoms # {'ellipsoid' if patchy else 'atomic'}\n\n"
    for i, position in enumerate(positions, 1):
        prefix = f"{i} 1 1 1.0" if patchy else f"{i} 1"
        atoms += prefix + " " + " ".join(f"{x:.12f}" for x in position) + "\n"
    if patchy:
        atoms += "\nEllipsoids\n\n"
        for i, quat in enumerate(quats, 1):
            atoms += f"{i} 1 1 1 " + " ".join(f"{q:.12f}" for q in quat) + "\n"
    (directory / "data.atoms").write_text(atoms)
    if model == "TABLE":
        write_table(directory / "pot11.dat", cutoff)


def run(directory, binary, *args, log_name="run.log", failure=None):
    with (directory / log_name).open("w") as file:
        result = subprocess.run([str(binary), *args], cwd=directory, stdout=file, stderr=subprocess.STDOUT)
    log = (directory / log_name).read_text(errors="replace")
    if failure is not None:
        if result.returncode == 0 or failure not in log:
            raise RuntimeError(f"{directory}: expected {failure}\n{log[-2500:]}")
    elif result.returncode:
        raise RuntimeError(f"{directory}: exit status {result.returncode}\n{log[-2500:]}")
    return re.sub(r"\x1b\[[0-9;]*m", "", log)


def number(log, prefix):
    match = re.search(re.escape(prefix) + rf"\s*({FLOAT})", log)
    if not match:
        raise RuntimeError(f"Missing {prefix!r}\n{log[-2500:]}")
    return float(match[1].upper().replace("D", "E"))


def sizes(log):
    return {int(size): [int(attempted), int(accepted)] for size, attempted, accepted in
            re.findall(r"^\s*VMMC_SIZE\s+(\d+)\s+(\d+)\s+(\d+)\s*$", log, re.M)}


def verify_batch(log, expected):
    histogram = sizes(log)
    assert sum(row[0] for row in histogram.values()) == expected, histogram
    assert sum(row[1] for row in histogram.values()) > 0, histogram
    assert "VMMC host/GPU energy drift" not in log
    return histogram


def host_checks(root, binary, legacy):
    for model in ("HS", "LJ", "SSP", "LJG", "SB"):
        directory = root / f"initial_{model}"
        write_case(directory, model, "plain", SEEDS[0], steps=10, explicit_vmmc=False)
        current = run(directory, binary, "energy", "datos.nml")
        energy = number(current, "HOST_ENERGY")
        if legacy and model != "HS":
            old = run(directory, legacy, "datos.nml", log_name="legacy.log")
            previous = number(old, "Total Initial Verification Energy:")
            assert math.isclose(energy, previous, rel_tol=1e-6, abs_tol=1e-12), (model, energy, previous)
        elif legacy:
            run(directory, legacy, "datos.nml", log_name="legacy.log")
            assert energy == 0
        print(f"{model} step-zero host energy {energy:.12g}", flush=True)

    for model in ("TABLE", "LJG", "SSP"):
        directory = root / f"rotation_{model}"
        write_case(directory, model, "only", SEEDS[0], steps=10, length=(7.2, 8.1, 9.2), vmmc_nmoves=4000)
        log = run(directory, binary, "rotation", "datos.nml")
        print(model, next(line for line in log.splitlines() if line.startswith("ROTATION_ERRORS")), flush=True)

    for model, weak in (("LJ", False), ("TABLE", False), ("LJG", False), ("SSP", False), ("SB", False), ("SSP", True)):
        directory = root / f"batch_{model}_{'128' if weak else '4'}"
        write_case(directory, model, "only", SEEDS[0], steps=3000 if not weak else 200, weak=weak)
        log = run(directory, binary, "batch", "datos.nml")
        histogram = verify_batch(log, (200 * 128 if weak else 3000 * 4))
        drift = number(log, "MAX_HOST_DRIFT")
        print(f"{directory.name} maximum energy drift {drift:.3g}, histogram {histogram}", flush=True)
        restart = (directory / "input-restart.nml").read_text()
        for key in ("vmmc", "n_vmmc", "vmmc_nmoves", "vmmc_dmax", "vmmc_rotmax"):
            assert re.search(rf"\b{key}\s*=", restart, re.I), (directory, key)
        run(directory, binary, "energy", "input-restart.nml", log_name="restart.log")

    directory = root / "invalid"
    write_case(directory, "LJ", "only", SEEDS[0], steps=10)
    original = (directory / "datos.nml").read_text()
    for before, after, message in (
        ("Nmove=0", "Nmove=-1", "VMMC: Nmove must be nonnegative"),
        ("n_vmmc=1", "n_vmmc=0", "VMMC: n_vmmc must be positive and vmmc_nmoves nonnegative"),
        ("vmmc_nmoves=0", "vmmc_nmoves=-1", "VMMC: n_vmmc must be positive and vmmc_nmoves nonnegative"),
        ("vmmc_dmax=0.85", "vmmc_dmax=0", "VMMC: vmmc_dmax must be finite and positive"),
        ("vmmc_rotmax=1.1", "vmmc_rotmax=4", "VMMC: vmmc_rotmax must be in (0,pi]"),
        ("model='LJ'", "model='HS'", "VMMC requires LJ, TABLE, LJG, SSP or SB"),
        ("lammps=.false.,", "lammps=.true.,", "VMMC with HMC requires SSP or TABLE"),
    ):
        text = original.replace(before, after)
        if before.startswith("lammps"):
            text = text.replace("model='LJ'", "model='SB'")
        (directory / "invalid.nml").write_text(text)
        run(directory, binary, "energy", "invalid.nml", failure=message)


def thermo(log, steps, eq, interval, *, hs=False):
    rows = []
    fields = 1 if hs else 2
    pattern = re.compile(r"^[ \t]*(\d+)" + (rf"[ \t]+({FLOAT})" * fields) + rf"(?:[ \t]+{FLOAT}){{6,}}[ \t]*$", re.M)
    expected = list(range(eq + interval, eq + steps + 1, interval))
    for match in pattern.finditer(log):
        step = int(match[1])
        if eq < step <= eq + steps and step % interval == 0:
            rows.append((step, *(float(value) for value in match.groups()[1:])))
    assert [row[0] for row in rows] == expected, rows[:20]
    return np.array(rows)[:, 1:]


def gpu_run(directory, binary, device):
    log = run(directory, binary, "datos.nml", str(device))
    assert "MAIN MONTE CARLO LOOP FINISHED" in log, f"{directory}\n{log[-2500:]}"
    assert "[ERROR]" not in log
    assert "Overlap found in final configuration" not in log
    return log


def gpu_smoke(root, binary, legacy, device):
    for model in ("HS", "LJ", "SSP"):
        current_dir = root / f"smoke_current_{model}"
        write_case(current_dir, model, "plain", SEEDS[0], steps=40)
        current = gpu_run(current_dir, binary, device)
        assert "VMMC step=" not in current
        if legacy:
            legacy_dir = root / f"smoke_legacy_{model}"
            write_case(legacy_dir, model, "plain", SEEDS[0], steps=40, explicit_vmmc=False)
            previous = gpu_run(legacy_dir, legacy, device)
            if model != "HS":
                for key in ("Initial GPU energy =", "Total Initial Verification Energy:"):
                    assert math.isclose(number(current, key), number(previous, key), rel_tol=1e-6, abs_tol=1e-12)
            np.testing.assert_array_equal(thermo(current, 40, 0, 10, hs=model == "HS"),
                                          thermo(previous, 40, 0, 10, hs=model == "HS"))
            assert (current_dir / "trajectory.lammpstrj").read_bytes() == (legacy_dir / "trajectory.lammpstrj").read_bytes()
    for model in ("LJ", "TABLE", "LJG", "SSP", "SB"):
        directory = root / f"smoke_vmmc_{model}"
        write_case(directory, model, "only", SEEDS[0], steps=100, vmmc_nmoves=7, cadence=2, npt=model == "TABLE")
        log = gpu_run(directory, binary, device)
        verify_batch(log, 350)
        gpu = number(log, "Final energy evaluated with GPU =")
        cpu = number(log, "CPU Final energy:")
        incremental = number(log, "Final energy after MC moves =")
        tolerance = 128 * np.finfo(np.float32).eps * max(1, abs(gpu), 0.05 * 4)
        assert abs(gpu - cpu) <= tolerance, (model, gpu, cpu)
        assert abs(gpu - incremental) <= tolerance, (model, gpu, incremental)


def cluster_fractions(path, model):
    """Per-frame fraction of particles in components of size 1, 2, 3 or >=4."""
    with path.open() as file:
        while file.readline():
            step = int(file.readline())
            file.readline()
            n = int(file.readline())
            file.readline()
            edges = np.array([np.diff([float(x) for x in file.readline().split()])[0] for _ in range(3)])
            file.readline()
            data = np.array([[float(x) for x in file.readline().split()] for _ in range(n)])
            xyz = data[:, 3:6]
            delta = xyz[None, :, :] - xyz[:, None, :]
            delta -= edges * np.rint(delta / edges)
            distance = np.linalg.norm(delta, axis=-1)
            if model == "SSP":
                w, v = data[:, 6:7], data[:, 7:10]
                v = v[:, None, :]
                cross = np.cross(v, PATCHES)
                patches = 0.5 * (PATCHES + 2 * (w[:, None, :] * cross + np.cross(v, cross)))
                candidates = np.argwhere(np.triu(distance < 1 + PATCH_CUTOFF, 1))
                i, j = candidates.T
                sites = delta[i, j, None, None, :] + patches[j, None, :, :] - patches[i, :, None, :]
                pairs = candidates[np.any(np.linalg.norm(sites, axis=-1) < PATCH_CUTOFF, axis=(1, 2))]
            else:
                pairs = np.argwhere(np.triu(distance < 1.35, 1))
            parents = list(range(n))

            def representative(i):
                while parents[i] != i:
                    i = parents[i]
                return i

            for i, j in pairs:
                parents[representative(j)] = representative(i)
            counts = np.bincount([representative(i) for i in range(n)])
            counts = counts[counts > 0]
            histogram = np.bincount(np.minimum(counts, 4), weights=counts, minlength=5)
            yield step, histogram[1:] / n


def compare(reference, estimate):
    mean_ref, mean = np.mean(reference), np.mean(estimate)
    sem_ref = np.std(reference, ddof=1) / np.sqrt(len(reference))
    sem = np.std(estimate, ddof=1) / np.sqrt(len(estimate))
    combined = np.hypot(sem_ref, sem)
    delta = abs(mean - mean_ref)
    return {"reference": float(mean_ref), "reference_se": float(sem_ref), "estimate": float(mean),
            "estimate_se": float(sem), "combined_se": float(combined),
            "passed": bool(delta <= 3 * combined)}


def gpu_sampling(root, binary, device, modes, labels):
    results = {}
    metrics = ("U/N", "P", "size 1", "size 2", "size 3", "size >=4")
    for label in labels:
        model = re.sub(r"\d+$", "", label)
        strong = label in ("LJ4", "TABLE4")
        weak = label == "SSP128"
        eq, steps, interval = (40000, 400000, 80) if strong else (16000, 160000, 80)
        if weak:
            eq, steps, interval = 10000, 40000, 200
        samples, histograms = {}, {}
        def replica(job):
            mode, base_seed = job
            seed = base_seed + 100003 * MODES.index(mode)
            directory = root / f"{label}_{mode}_{seed}"
            cadence = 10 if weak else 1
            write_case(directory, model, mode, seed, steps=steps, eq=eq, interval=interval,
                       small_n=int(label[-1]) if not weak else 4, weak=weak, cadence=cadence)
            gpu = devices.get()
            try:
                log = gpu_run(directory, binary, gpu)
            finally:
                devices.put(gpu)
            histogram = None
            if mode != "plain" and not mode.startswith("avbmc"):
                n = 128 if weak else int(label[-1])
                histogram = verify_batch(log, (eq + steps) // cadence * n)
            state = thermo(log, steps, eq, interval)
            frames = list(cluster_fractions(directory / "trajectory.lammpstrj", model))
            # The final-config writer appends a snapshot labeled istep_fin.
            assert frames[-1][0] == steps
            production = [(step, fractions) for step, fractions in frames[:-1] if step > eq]
            assert [step for step, _ in production] == list(range(eq + interval, eq + steps + 1, interval))
            fractions = [rows for _, rows in production]
            return np.column_stack((state, fractions)).mean(axis=0), histogram

        # Replicas are independent. MCCB_VMMC_DEVICES (comma-separated GPU indices)
        # spreads them over several GPUs, at most MCCB_VMMC_PER_GPU at once on each.
        jobs = [(mode, base_seed) for mode in modes for base_seed in SEEDS]
        ids = [int(x) for x in os.environ.get("MCCB_VMMC_DEVICES", str(device)).split(",")]
        devices = queue.Queue()
        for _ in range(int(os.environ.get("MCCB_VMMC_PER_GPU", "1"))):
            for gpu_id in ids:
                devices.put(gpu_id)
        with ThreadPoolExecutor(max_workers=devices.qsize()) as pool:
            outcomes = list(pool.map(replica, jobs))
        for mode in modes:
            picked = [out for (m, _), out in zip(jobs, outcomes) if m == mode]
            samples[mode] = np.array([row for row, _ in picked])
            histograms[mode] = [h for _, h in picked if h is not None]
        comparisons = {
            f"{mode} vs {modes[0]}": {name: compare(samples[modes[0]][:, i], samples[mode][:, i])
                                    for i, name in enumerate(metrics)}
            for mode in modes[1:]
        }
        size_coverage = {}
        if strong:
            for mode in modes:
                if mode == "plain" or mode.startswith("avbmc"):
                    continue
                total = sum(counts[0] for hist in histograms[mode] for counts in hist.values())
                attempted = sum(counts[0] for hist in histograms[mode] for size, counts in hist.items() if size > 2)
                accepted = sum(counts[1] for hist in histograms[mode] for size, counts in hist.items() if size > 2)
                size_coverage[mode] = {"attempted": attempted, "accepted": accepted, "total": total,
                                       "fraction": attempted / total,
                                       "passed": attempted / total > 0.001 and accepted > 0}
        results[label] = {"comparisons": comparisons, "pseudocluster_histograms": histograms,
                          "size_coverage": size_coverage}
        print(f"{label}: {json.dumps(results[label])}", flush=True)
    if dump := os.environ.get("MCCB_VMMC_DUMP"):
        Path(dump).write_text(json.dumps(results, indent=2) + "\n")
    failed = [f"{label} {mode} {metric}" for label, result in results.items()
              for mode, comparisons in result["comparisons"].items() for metric, value in comparisons.items()
              if not value["passed"]]
    failed += [f"{label} {mode} size > 2 coverage" for label, result in results.items()
               for mode, value in result["size_coverage"].items() if not value["passed"]]
    assert not failed, failed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=("host", "gpu-smoke", "gpu-sampling"))
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--legacy", type=Path)
    parser.add_argument("--device", type=int, default=0)
    parser.add_argument("--work", type=Path, help="parent directory for retained fixtures and logs")
    parser.add_argument("--modes", nargs="+", choices=MODES, default=MODES[:4])
    parser.add_argument("--labels", nargs="+", choices=LABELS, default=LABELS)
    args = parser.parse_args()
    if args.suite == "gpu-sampling" and (len(set(args.modes)) != len(args.modes) or len(args.modes) < 2
                                        or args.modes[0] != "plain"):
        parser.error("sampling needs plain first and at least one distinct VMMC mode")

    if args.work:
        args.work.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="vmmc3d-", dir=args.work)).resolve()
    print(f"Fixtures and logs in {root}", flush=True)
    binary = args.binary.resolve()
    legacy = args.legacy.resolve() if args.legacy else None
    if args.suite == "host":
        host_checks(root, binary, legacy)
    elif args.suite == "gpu-smoke":
        gpu_smoke(root, binary, legacy, args.device)
    else:
        gpu_sampling(root, binary, args.device, args.modes, args.labels)


if __name__ == "__main__":
    main()
