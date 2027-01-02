#!/usr/bin/env python3
"""Check wrong results without a message, with the decks in silent_decks.

The decks and most of the corrections are from the patch collection at
https://github.com/EastElectricSRL/CalculiX/tree/patches (GPL version 2); the
number of the patch is given at each test. The expected values are calculated
by hand in the decks, or come from the same model without the critical feature.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

DECKS = Path(__file__).resolve().parent / "silent_decks"
NUMBER = r"[-+]?\d+\.\d+(?:E[-+]?\d+)?"


def execute(ccx, folder, name, deck=None):
    """Run a deck of silent_decks, or the given text; return the log."""
    if deck is None:
        deck = (DECKS / f"{name}.inp").read_text()
    Path(folder, f"{name}.inp").write_text(deck)
    result = subprocess.run([str(ccx), name], cwd=folder, text=True,
                            capture_output=True, timeout=60,
                            # fill allocated memory: no zeros by chance
                            env=dict(os.environ, OMP_NUM_THREADS="1",
                                     MALLOC_PERTURB_="85"))
    assert result.returncode == 0, (
        f"{name}: exit code {result.returncode}\n"
        + result.stdout[-600:] + result.stderr)
    return result.stdout


def results(ccx, name, deck=None):
    """Return the log and the .dat file."""
    with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
        log = execute(ccx, folder, name, deck)
        return log, Path(folder, f"{name}.dat").read_text()


def numbers(text):
    return [float(x) for x in re.findall(NUMBER, text, re.I)]


def node(dat, number):
    """Return the values of a node in every block of the .dat file."""
    return [numbers(line) for line in re.findall(
        rf"^ +{number}( +{NUMBER}.*)$", dat, re.M)]


def close(actual, expected, tolerance, what):
    assert math.isclose(actual, expected, rel_tol=tolerance), \
        f"{what}: {actual}, expected {expected}"


def coriolis(ccx):
    """Patch 08: all frequencies of *COMPLEX FREQUENCY,CORIOLIS."""
    for name, expected in (("coriolis_twins", (970., 1030., 1170., 1230.)),
                           ("coriolis_skip", (950., 1050., 1150., 1250.))):
        dat = results(ccx, name)[1]
        table = dat.split("E I G E N V A L U E   O U T P U T")[-1]
        rows = re.findall(rf"^ +\d+ +({NUMBER}) +{NUMBER} +({NUMBER}) *$",
                          table, re.M)
        assert len(rows) >= 4, name
        for (real, imaginary), value in zip(rows, expected):
            close(float(real), value, 1e-5, name)
            assert abs(float(imaginary)) < 1e-2, f"{name}: {imaginary}"


def truss_supports(ccx):
    """Patch 11, #164: changed support displacements of a truss."""
    step2 = node(results(ccx, "truss_supports")[1], 3)[-1]
    close(step2[0], 1e-3, 1e-5, "U1")
    close(step2[1], 1e-3 - 3.367175e-4, 1e-5, "U2")


def wave_speed(ccx):
    """Patch 29: time increment of orthotropic materials, explicit dynamics."""
    for name, speeds, increment in (
            ("wave_speed", (8660254., 9287088., 6000980.), 5.716781e-7),
            ("wave_speed_direction", (1e7,), 5.309225e-7)):
        log, dat = results(ccx, name)
        actual = re.findall(rf"Wave Speed for mat\. +\d+ +({NUMBER})", log)
        assert len(actual) == len(speeds), name
        for a, b in zip(actual, speeds):
            close(float(a), b, 1e-3, name)
        selected = re.search(rf"SELECTED time increment[^:]*: *({NUMBER})",
                             log, re.I).group(1)
        close(float(selected), increment, 1e-3, name)
        assert "nan" not in dat.lower(), name


def elset_end(ccx):
    """Patch 33, PR #189: *ELSET,GENERATE ending after the last element."""
    for name in ("set_end_lost", "set_end_beyond"):
        dat = results(ccx, name)[1]
        close(numbers(dat.split("total force")[-1])[-1], 4., 1e-5, name)


def heated_buckling(ccx):
    """Patch 44, #296: *BUCKLE with PERTURBATION after a heated step."""
    for name in ("column_heated", "column_hot_modulus"):
        dat = results(ccx, name)[1]
        table = dat.split("B U C K L I N G   F A C T O R   O U T P U T")[-1]
        # Euler: 10.80
        close(float(re.search(rf"^ +1 +({NUMBER}) *$", table, re.M).group(1)),
              10.8, 5e-3, name)


def contact_increment(ccx):
    """Patch 46, #378: dynamics with an open gap, and a tie in tension."""
    for name in ("impact_gap", "tied_tension"):
        with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
            execute(ccx, folder, name)
            last = Path(folder, f"{name}.sta").read_text().splitlines()[-1]
            dat = Path(folder, f"{name}.dat").read_text()
        close(float(last.split()[4]), 1.2e-4, 1e-5, f"{name}, time")
        forces = [numbers(block.split("\n\n")[1])[-1]
                  for block in dat.split(" total force ")[1:]]
        # v*sqrt(K*m)
        close(max(map(abs, forces)), 279.3, 5e-3, f"{name}, peak force")


DAMAGE = """*PLASTIC
1.E6,0.
1.1E6,1000.
*DAMAGE INITIATION,CRITERION=JOHNSON COOK
1.,1.,-1.,0.,1.,1000.,500.,1.E-2,
0.045,293.
"""


def restart_dynamic(ccx):
    """Patch 48: *DYNAMIC after *RESTART,READ from a static step."""
    for damage in (False, True):
        decks = {name: (DECKS / f"{name}.inp").read_text() for name in
                 ("two_steps", "restart_static", "restart_dynamic")}
        if damage:  # one more field with values at the integration points
            for name in ("two_steps", "restart_static"):
                deck = decks[name]
                assert deck.count("210000, 0.\n") == 1
                deck = deck.replace("210000, 0.\n", "210000, 0.\n" + DAMAGE)
                decks[name] = deck.replace(
                    "*STEP", "*INITIAL CONDITIONS,TYPE=TEMPERATURE\n"
                    "NALL,293.\n*STEP", 1)
        with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
            for name in ("two_steps", "restart_static"):
                execute(ccx, folder, name, decks[name])
            shutil.copy(Path(folder, "restart_static.rout"),
                        Path(folder, "restart_dynamic.rin"))
            execute(ccx, folder, "restart_dynamic", decks["restart_dynamic"])
            expected, actual = (
                node(Path(folder, f"{name}.dat").read_text(), 11)
                for name in ("two_steps", "restart_dynamic"))
        assert len(actual) == 20 and len(expected) >= 20, (
            len(actual), len(expected))
        for a, b in zip(actual, expected[-20:]):
            close(a[0], b[0], 1e-5, f"damage={damage}")
        if not damage:
            close(actual[0][0], 4.049273e-4, 1e-4, "first increment")


def matrix_storage(ccx):
    """Patch 50: mass matrix in local axes, SOLVER=MATRIXSTORAGE,GLOBAL=NO."""
    for name in ("ax_global", "ax_first", "ax_last", "ax_unused"):
        # local axes: x'=y, y'=-x
        turned = {"ax_global": (), "ax_last": range(5, 9)}.get(
            name, range(1, 5))
        with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
            execute(ccx, folder, name)
            dofs = [tuple(map(int, x.split("."))) for x in
                    Path(folder, f"{name}.dof").read_text().split()]
            for kind, expected in (("sti", 0.), ("mas", 3.)):
                rows = [line.split() for line in Path(
                    folder, f"{name}.{kind}").read_text().splitlines()]
                size = max(abs(float(r[2])) for r in rows)
                # rigid translation in global x: no force, mass 3
                u = [{True: (0., -1., 0.), False: (1., 0., 0.)}[
                    n in turned][k - 1] for n, k in dofs]
                force = [0.] * len(dofs)
                for i, j, value in ((int(r[0]) - 1, int(r[1]) - 1,
                                     float(r[2])) for r in rows):
                    force[i] += value * u[j]
                    if i != j:
                        force[j] += value * u[i]
                if kind == "sti":
                    assert max(map(abs, force)) < 1e-9 * size, f"{name}.sti"
                else:
                    close(sum(a * b for a, b in zip(u, force)), expected,
                          1e-9, f"{name}.mas")


TESTS = (coriolis, truss_supports, wave_speed, elset_end, heated_buckling,
         contact_increment, restart_dynamic, matrix_storage)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", type=Path, required=True)
    ccx = parser.parse_args().ccx.resolve()
    failed = 0
    with ThreadPoolExecutor(4) as pool:
        for test, job in [(t, pool.submit(t, ccx)) for t in TESTS]:
            error = job.exception()
            failed += error is not None
            print(f"{'FAIL' if error else 'ok  '} {test.__doc__.strip()}"
                  + (f"\n     {type(error).__name__}: {error}" if error else ""))
    raise SystemExit(1 if failed else 0)


if __name__ == "__main__":
    main()
