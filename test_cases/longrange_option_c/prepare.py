#!/usr/bin/env python3
"""Generate the test inputs and initial states under a supplied scratch path."""

import argparse
import itertools
import math
from pathlib import Path
import random
import re

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
WCA_CUTOFF = 2 ** (1 / 6)
LR_CUTOFF = 2.5
LR_AMPLITUDE = 0.15
LR_KAPPA = 1.0


def override(text, **values):
    for key, value in values.items():
        text, count = re.subn(rf"\b{key}\s*=\s*[^,\n!]+", f"{key}={value}", text, flags=re.I)
        if count == 0:
            raise ValueError(f"{key} is missing from the source input")
    return text


def configuration(path, length, points, patchy=False):
    types = 2 if patchy else 1
    with path.open("w") as out:
        print("Option C validation configuration\n", file=out)
        print(f"{len(points)} atoms", file=out)
        if patchy:
            print(f"{len(points)} ellipsoids", file=out)
        print(f"{types} atom types\n", file=out)
        for axis in "xyz":
            print(f"0 {length} {axis}lo {axis}hi", file=out)
        print("\nAtoms # ellipsoid" if patchy else "\nAtoms # atomic", file=out)
        for i, point in enumerate(points, 1):
            species = 1 + (i - 1) % types
            props = " 1 1.0" if patchy else ""
            print(f"{i} {species}{props}", *[f"{x:.9f}" for x in point], file=out)
        if patchy:
            print("\nEllipsoids", file=out)
            for i in range(1, len(points) + 1):
                print(i, "1 1 1 1 0 0 0", file=out)


def fcc():
    rng = random.Random(82711)
    edge = 11.2
    basis = [(0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]
    points = [
        tuple(((i + b + 0.125) * edge / 5 + rng.uniform(-0.15, 0.15)) % edge for i, b in zip(cell, offset))
        for cell, offset in itertools.product(itertools.product(range(5), repeat=3), basis)
    ]
    return edge, points


def ssp_state(nside, n_part):
    rng = random.Random(345)
    pitch = 1.75
    sites = list(itertools.product(range(nside), repeat=3))
    points = [
        tuple((i + 0.5) * pitch + rng.uniform(-0.10, 0.10) for i in site)
        for site in rng.sample(sites, n_part)
    ]
    return pitch * nside, points


def table(path, full):
    cutoff = LR_CUTOFF if full else WCA_CUTOFF
    n = 60001
    rmin = 0.65
    with path.open("w") as out:
        print("# WCA plus shifted Yukawa" if full else "# WCA", file=out)
        print(f"\nPAIR\nN {n} R {rmin} {cutoff:.16g}\n", file=out)
        for index in range(n):
            radius = rmin + (cutoff - rmin) * index / (n - 1)
            energy, force = 0.0, 0.0
            if radius < WCA_CUTOFF:
                inv6 = radius ** -6
                energy = 4 * (inv6 * inv6 - inv6) + 1
                force = 24 * inv6 * (2 * inv6 - 1) / radius
            if full and radius < LR_CUTOFF:
                screened = math.exp(-LR_KAPPA * radius) / radius
                energy += LR_AMPLITUDE * (screened - math.exp(-LR_KAPPA * LR_CUTOFF) / LR_CUTOFF)
                force += LR_AMPLITUDE * screened * (LR_KAPPA + 1 / radius)
            print(f"{index + 1} {radius:.15e} {energy:.15e} {force:.15e}", file=out)


def make_case(root, case, input_text, state):
    path = root / case
    path.mkdir()
    (path / "input.nml").write_text(input_text)
    length, points = state
    configuration(path / "data.atoms", length, points, patchy=case.startswith(("measure", "ssp")))
    return path


def prepare(root):
    root.mkdir()
    iso = (HERE / "isotropic.nml").read_text()
    lr = (HERE / "yukawa.nml").read_text()
    state = fcc()
    table(root / "wca11.dat", full=False)
    table(root / "reference11.dat", full=True)
    short = override(iso, istep_fin=36, Neq=0, Nsave=6, Ndump=6, Nrestart=24)
    cases = {
        "baseline": short,
        "off": short,
        "zero": short + override(lr, yuk_A=0, n_block=5),
        "rollback": override(short, istep_fin=120, hmax=0.15)
        + override(lr, yuk_A=50, n_block=3).replace("/\n", "  lr_check=.true.\n/\n"),
        "reference": override(iso, rangepp=LR_CUTOFF, table_file_mc="'reference'"),
    }
    cases.update({f"correct-{n}": iso + override(lr, n_block=n) for n in (1, 2, 5)})
    for name, text in cases.items():
        path = make_case(root, name, text, state)
        table_name = "reference11.dat" if name == "reference" else "wca11.dat"
        (path / table_name).symlink_to(root / table_name)

    for table_style in (False, True):
        base = REPO / f"examples/HMC/datos_ssp_hmc{'_table' if table_style else ''}.nml"
        ssp = override(
            base.read_text(),
            istep_fin=24, Neq=0, Nmove=8, Nsave=4, Ndump=6, Nrestart=24,
            data_file="'data.atoms'", Ecpu_check=".false.", ncluster=0,
            Nmc_hmc=7, hmc_freq=7, Nmd=5, Nmd_hmc=5, hmax=0.020,
            displ_update=".false.", use_gpu=".false.",
        )
        cfg = (
            "&LongRange_Params\n long_range=.true., n_block=3, lr_check=.true.,\n"
            " yuk_types=0, yuk_A=2.1295, yuk_kappa=0.05612, yuk_rc=6.0\n/\n"
        )
        style = "table" if table_style else "analytic"
        path = make_case(root, f"ssp-{style}", ssp + cfg, ssp_state(8, 320))
        if table_style:
            for source in sorted((REPO / "examples/HMC").glob("salr_*.dat")):
                (path / source.name).symlink_to(source)
        else:
            ssponly = override(
                ssp, istep_fin=5000, Nsave=250, Ndump=5000, Nrestart=5000,
                lammps=".false.", Nmc_hmc=0, hmc_freq=0, rangepp=1.35, Rc_factor=1.20,
            )
            state = ssp_state(16, 2400)
            for n in (1, 2, 5, 10, 50):
                settings = override(cfg, n_block=n, lr_check=".false.").replace("/\n", " lr_mode='measure'\n/\n")
                make_case(root, f"measure-{n}", ssponly + settings, state)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    prepare(parser.parse_args().work.resolve())
