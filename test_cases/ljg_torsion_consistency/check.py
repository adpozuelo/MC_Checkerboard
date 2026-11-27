#!/usr/bin/env python3
"""Compare LJG torsion energies and checkpoint drift against a NumPy reference."""

import argparse
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np


BOX = 12.0
CUTOFF = 2.5
ANGULAR_WIDTH = 0.55
TORSION_WIDTH = 0.40
ANGLES = (0.73, 3.05, -1.37)
PATCHES = np.array([[1.0, 0.3, 0.0], [-1.0, 0.0, 0.35]])
TILTED = np.array([[0.4, 0.9, 0.2], [-0.5, 0.1, 0.8]])
PARALLEL = np.array([[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])
DEPTH = np.array([[0.7, 1.0], [1.0, 0.8]])
CENTERS = np.array([
    [-0.6, -2.0, -2.0], [0.56, -2.0, -2.0],
    [-0.6, 2.0, -2.0], [0.58, 2.0, -2.0],
    [-0.6, -2.0, 2.0], [0.62, -2.0, 2.0],
    [-0.6, 2.0, 2.0], [0.66, 2.0, 2.0],
])
SWEEPS = 245
RESTART = 7
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"


def quaternions(parallel=False):
    # The first dimer crosses the wrap at pi for its best-aligned patch pair.
    theta = np.zeros(8) if parallel else np.array([0.0, 1.98, 0.2, -0.31, -0.4, 0.62, 0.6, -2.1])
    return np.column_stack((np.cos(theta / 2), np.sin(theta / 2), np.zeros((len(theta), 2))))


def rotate(quat, vectors):
    quat = quat / np.linalg.norm(quat)
    cross = np.cross(quat[1:], vectors)
    return vectors + 2 * (quat[0] * cross + np.cross(quat[1:], cross))


def reference_energy(refs, quats):
    patch_axes = PATCHES / np.linalg.norm(PATCHES, axis=1, keepdims=True)
    ref_axes = refs / np.linalg.norm(refs, axis=1, keepdims=True)
    patch_axes = [rotate(q, patch_axes) for q in quats]
    ref_axes = [rotate(q, ref_axes) for q in quats]
    shift = CUTOFF**-12 - CUTOFF**-6
    crossover = (0.5 * (1 + np.sqrt(1 + 4 * shift)))**(-1 / 6)
    energy = 0.0
    for i, j in zip(*np.triu_indices(len(CENTERS), 1)):
        delta = CENTERS[j] - CENTERS[i]
        delta -= BOX * np.rint(delta / BOX)
        distance = np.linalg.norm(delta)
        if distance >= CUTOFF:
            continue
        radial = 4 * (distance**-12 - distance**-6 - shift)
        if distance < 0.98:
            energy += radial
            continue
        bond = delta / distance
        theta_i = np.arccos(np.clip(patch_axes[i] @ bond, -1, 1))
        theta_j = np.arccos(np.clip(-patch_axes[j] @ bond, -1, 1))
        refs_i, refs_j = ref_axes[i], ref_axes[j]
        projections_i = refs_i - (refs_i @ bond)[:, None] * bond
        projections_j = refs_j - (refs_j @ bond)[:, None] * bond
        factors = []
        for a, u in enumerate(projections_i):
            for b, v in enumerate(projections_j):
                if np.linalg.norm(u) == 0 or np.linalg.norm(v) == 0:
                    continue
                phi = np.arctan2(np.cross(u, v) @ bond, u @ v)
                offset = (phi - np.array(ANGLES) + np.pi) % (2 * np.pi) - np.pi
                exponent = ((theta_i[a]**2 + theta_j[b]**2) / (2 * ANGULAR_WIDTH**2)
                            + np.min(offset**2) / (2 * TORSION_WIDTH**2))
                factors.append(DEPTH[a, b] * np.exp(-exponent))
        if factors:
            switch = 0.5 * (1 + np.tanh(1000 * (distance - crossover)))
            energy += radial * (1 - switch + switch * max(factors))
    return energy


def write_fixture(directory, refs, quats):
    directory.mkdir()
    text = f"""&Control_Params
  istep_ini=0, istep_fin={SWEEPS}, Neq=0, Nmove=8,
  Nsave=13, Ndump=1000, Nrestart={RESTART}, Npart_types=1,
  data_file='data.atoms', Ecpu_check=.true., imovie=.false.,
  traj_format='plain', ncluster=0, lammps=.false., avbmc=.false.
/
&MC_Params
  hmax=0.001, omax=0.35, temp0=0.85, temp1=0.85,
  npt=.false., displ_update=.false., seed=345, swap_moves=.false.
/
&Potential_Params
  model='LJG', rangepp={CUTOFF}, sigma_jon_aux={ANGULAR_WIDTH},
  sigma_tor_jon={TORSION_WIDTH}, bool_tor=1
/
--- TOPOLOGY AND PATCH GEOMETRY DATA ---
2
"""
    for patch, ref in zip(PATCHES, refs):
        text += "".join(f"{value:12.8f}" for value in (*patch, *ref))
        text += f"   {len(ANGLES):3d}" + "".join(f"{angle:12.6f}" for angle in ANGLES) + "\n"
    text += "--- VPOT MATRIX ---\n" + "".join(f"{a} {b}\n" for a, b in DEPTH)
    (directory / "datos.nml").write_text(text)

    data = f"LJG torsion regression\n\n{len(CENTERS)} atoms\n{len(CENTERS)} ellipsoids\n1 atom types\n\n"
    data += "".join(f"{-BOX / 2} {BOX / 2} {axis}lo {axis}hi\n" for axis in "xyz")
    data += "\nAtoms # ellipsoid\n\n"
    data += "".join(f"{i} 1 1 1.0 {x:.12f} {y:.12f} {z:.12f}\n"
                    for i, (x, y, z) in enumerate(CENTERS, 1))
    data += "\nEllipsoids\n\n"
    data += "".join(f"{i} 1 1 1 " + " ".join(f"{value:.12f}" for value in q) + "\n"
                    for i, q in enumerate(quats, 1))
    (directory / "data.atoms").write_text(data)


def run(binary, directory, device=None):
    args = [str(binary), "datos.nml"]
    if device is not None:
        args.append(str(device))
    result = subprocess.run(args, cwd=directory, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=180, check=False)
    log = re.sub(r"\x1b\[[0-9;]*m", "", result.stdout)
    if result.returncode or (device is not None and "Simulation completely finished" not in log):
        raise AssertionError(f"{binary} failed in {directory.name} (exit {result.returncode})\n{log}")
    return log


def number(value):
    return float(value.replace("D", "E").replace("d", "e"))


def energy_from(log, label):
    match = re.search(re.escape(label) + rf"\s*({NUMBER})", log)
    if not match:
        raise AssertionError(f"Missing {label!r} in simulation output\n{log}")
    return number(match[1])


def check_energy(label, actual, expected, rtol=1e-5):
    np.testing.assert_allclose(actual, expected, rtol=rtol, atol=0, err_msg=label)


def check_drift(log, expected):
    checkpoints = re.findall(
        rf"\[CHECKPOINT\] Saved at step:\s*(\d+)\s*\| En_tot =\s*({NUMBER})\s*\| Drift =\s*({NUMBER})", log
    )
    steps = [int(step) for step, _, _ in checkpoints]
    if steps != list(range(RESTART, SWEEPS + 1, RESTART)):
        raise AssertionError(f"Unexpected checkpoint steps {steps}")
    energies = np.array([number(energy) for _, energy, _ in checkpoints])
    drifts = np.array([number(drift) for _, _, drift in checkpoints])
    if np.ptp(energies) < 1e-3:
        raise AssertionError("Checkpoint energies did not change appreciably during sampling")
    # The production binary uses single precision. Allow for summation of
    # multiple move deltas and GPU reductions between checkpoints.
    tolerance = 64 * np.finfo(np.float32).eps * np.maximum(abs(expected), np.abs(energies))
    if np.any(drifts > tolerance):
        raise AssertionError(f"Checkpoint drift exceeded single-precision round-off: {drifts.max():.4e}")
    return drifts.max()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host-bin", type=Path)
    parser.add_argument("--gpu-bin", type=Path)
    parser.add_argument("--legacy-host", type=Path, help="also run an unmodified 2.9.2 host probe")
    parser.add_argument("--legacy-gpu", type=Path, help="check the equal-vector case against a 2.9.2 GPU binary")
    parser.add_argument("--device", type=int, default=0)
    args = parser.parse_args()
    if not args.host_bin and not args.gpu_bin:
        parser.error("supply --host-bin and/or --gpu-bin")
    if args.legacy_gpu and not args.gpu_bin:
        parser.error("--legacy-gpu requires --gpu-bin")

    expected_tilted = reference_energy(TILTED, quaternions())
    expected_legacy = reference_energy(PATCHES, quaternions())
    if abs(expected_tilted - expected_legacy) <= 0.1 * abs(expected_tilted):
        raise AssertionError("Fixture does not discriminate between reference vectors and patch axes")
    cpu_label = "Total Initial Verification Energy:"
    with tempfile.TemporaryDirectory(prefix="ljg-torsion-") as tmp:
        for name, refs, quats in (
            ("tilted", TILTED, quaternions()),
            ("equal", PATCHES, quaternions()),
            ("parallel", PARALLEL, quaternions(parallel=True)),
        ):
            directory = Path(tmp) / name
            write_fixture(directory, refs, quats)
            expected = reference_energy(refs, quats)
            if args.host_bin:
                cpu = energy_from(run(args.host_bin.resolve(), directory), cpu_label)
                check_energy(f"{name} CPU vs NumPy", cpu, expected)
                print(f"{name} CPU {cpu:.9g}, NumPy {expected:.9g}")
            if args.legacy_host and name != "parallel":
                baseline = energy_from(run(args.legacy_host.resolve(), directory), cpu_label)
                check_energy(f"{name} pre-fix CPU vs patch-axis NumPy", baseline, expected_legacy)
                if name == "tilted":
                    if np.isclose(baseline, expected, rtol=1e-5, atol=0):
                        raise AssertionError("Pre-fix CPU unexpectedly passed with tilted references")
                    print(f"tilted pre-fix CPU {baseline:.9g} fails the reference-vector comparison")
                elif args.host_bin:
                    check_energy("equal CPU vs pre-fix CPU", cpu, baseline, rtol=1e-6)
            if args.gpu_bin and name != "parallel":
                log = run(args.gpu_bin.resolve(), directory, args.device)
                cpu = energy_from(log, cpu_label)
                gpu = energy_from(log, "Initial GPU energy =")
                check_energy(f"{name} GPU vs NumPy", gpu, expected)
                check_energy(f"{name} CPU vs NumPy", cpu, expected)
                check_energy(f"{name} GPU vs CPU", gpu, cpu)
                if name == "equal" and args.legacy_gpu:
                    old_log = run(args.legacy_gpu.resolve(), directory, args.device)
                    old_gpu = energy_from(old_log, "Initial GPU energy =")
                    check_energy("equal GPU vs pre-fix GPU", gpu, old_gpu, rtol=1e-6)
                drift = check_drift(log, expected)
                print(f"{name} GPU {gpu:.9g}, CPU {cpu:.9g}, max checkpoint drift {drift:.4e}")


if __name__ == "__main__":
    main()
