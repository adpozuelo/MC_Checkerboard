#!/usr/bin/env python3
"""Check correctness controls and report block means with standard errors."""

import argparse
import math
from pathlib import Path
import re
from statistics import mean, stdev


def last_stats(path):
    lines = re.findall(r"^ LR final step=.*$", path.read_text(), re.M)
    return {key: float(value) for key, value in re.findall(r"(\w+)=\s*([^ ]+)", lines[-1])}


def check_hmc(path, steps):
    log = path.read_text()
    matches = re.findall(
        r"LR HMC check step=\s*(\d+) host=\s*(\S+) full-minus-short=\s*(\S+) difference=\s*(\S+)", log
    )
    assert [int(item[0]) for item in matches] == steps, f"{path}: missing HMC diagnostic"
    for step, host, lammps, diff in matches:
        host, lammps, diff = map(float, (host, lammps, diff))
        assert math.isclose(host, lammps, rel_tol=1e-8, abs_tol=1e-8), (path, step, host, lammps)
        print(f"{path.parent.name} step {step}: host {host:.15g} LAMMPS {lammps:.15g} diff {diff:.3g}")


def samples(path, reference):
    log = (path / "run.log").read_text()
    if reference:
        ul = {int(i): float(u) for i, u in (line.split() for line in (path / "yukawa.dat").read_text().splitlines())}
        rows = [line.split() for line in log.splitlines() if re.match(r"^\s+\d+\s+[-\d]+\.\d{8}\s+", line)]
        values = {int(row[0]): (float(row[1]), ul[int(row[0])], float(row[2])) for row in rows if int(row[0]) > 10000}
    else:
        rows = re.findall(r"^ LR sample (\d+)\s+(\S+)\s+(\S+)\s+(\S+)", log, re.M)
        values = {int(i): tuple(map(float, cols)) for i, *cols in rows}
    return [values[i] for i in sorted(values) if i > 10000]


def batch_stats(values, size=20):
    means = [mean(values[i : i + size]) for i in range(0, len(values) - size + 1, size)]
    assert len(means) >= 10, "too few complete statistical batches"
    return mean(means), stdev(means) / math.sqrt(len(means))


def compare_ensemble(root):
    labels = ("E_total/N", "U_long/N", "P")
    cases = ["reference", "correct-1", "correct-2", "correct-5"]
    results = {}
    for case in cases:
        values = samples(root / case, reference=(case == "reference"))
        results[case] = [batch_stats(series) for series in zip(*values)]
        rate = 1.0 if case == "reference" else last_stats(root / case / "run.log")["rate"]
        print(case, f"acceptance={rate:.6f}", *(f"{name}={m:.8g} ± {se:.2g}" for name, (m, se) in zip(labels, results[case])))
    for case in cases[1:]:
        for label, (a, ea), (b, eb) in zip(labels, results["reference"], results[case]):
            z = abs(a - b) / math.hypot(ea, eb)
            print(f"{case} {label}: difference {z:.2f} combined standard errors")
            assert z <= 3.0, f"{case} {label}: difference exceeds 3 pooled standard errors"


def controls(root):
    for case, expected in (("T0", "baseline"), ("T1", "zero")):
        for name in ("run-data.dat", "trajectory.lammpstrj", "data.restart"):
            assert (root / "off" / name).read_bytes() == (root / expected / name).read_bytes(), (case, name)
        def trace(folder):
            log = (root / folder / "run.log").read_text()
            return re.findall(r"^\s+(\d+\s+[-\d]+\.\d{8})\s+", log, re.M)
        assert trace("off") == trace(expected) and trace("off"), case
        print(f"{case}: energy traces and trajectory/restart files match byte for byte")
    zero = last_stats(root / "zero" / "run.log")
    assert zero["accepted"] == zero["blocks"] > 0 and zero["mean_dU"] == 0.0, zero
    log = root / "rollback" / "run.log"
    assert "LR rollback bit-exact" in log.read_text(), "no rejected blocks exercised rollback"
    stats = last_stats(log)
    print(f"T1 {int(zero['accepted'])}/{int(zero['blocks'])} accepted")
    print(f"T2 {int(stats['blocks'] - stats['accepted'])} bit-exact rollbacks")


def measure(root):
    print("n_block blocks mean_dU sd_dU gaussian_accept mean_Metropolis actual")
    for n in (1, 2, 5, 10, 50):
        stats = last_stats(root / f"measure-{n}" / "run.log")
        assert stats["accepted"] == stats["blocks"] > 0, stats
        print(n, int(stats["blocks"]), *(stats[key] for key in ("mean_dU", "sd_dU", "gaussian", "mean_Metropolis", "rate")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("suite", choices=["controls", "ensemble", "measure", "hmc", "lammps"])
    args = parser.parse_args()
    if args.suite == "hmc":
        for style in ("analytic", "table"):
            log = args.work / f"ssp-{style}" / "run.log"
            check_hmc(log, [7, 14, 21])
            text = log.read_text()
            assert len(re.findall(r"\[HMC Step\s+\d+\] (?:ACCEPTED|REJECTED)", text)) == 3
            assert not re.search(r"(?<![A-Za-z])(?:NaN|[-+]?Inf)(?![A-Za-z])", text)
    elif args.suite == "lammps":
        for style in ("analytic", "table"):
            check_hmc(args.work / f"cpu-{style}" / "run.log", [0])
    else:
        {"controls": controls, "ensemble": compare_ensemble, "measure": measure}[args.suite](args.work)
