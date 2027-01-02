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


def execute(ccx, folder, name, deck=None, threads=1):
    """Run a deck of silent_decks, or the given text; return the log."""
    if deck is None:
        deck = (DECKS / f"{name}.inp").read_text()
    Path(folder, f"{name}.inp").write_text(deck)
    result = subprocess.run([str(ccx), name], cwd=folder, text=True,
                            capture_output=True, timeout=60,
                            # fill allocated memory: no zeros by chance
                            env=dict(os.environ, OMP_NUM_THREADS=str(threads),
                                     CCX_NPROC_EQUATION_SOLVER="1",
                                     MALLOC_PERTURB_="85"))
    assert result.returncode == 0, (
        f"{name}: exit code {result.returncode}\n"
        + result.stdout[-600:] + result.stderr)
    return result.stdout


def results(ccx, name, deck=None, threads=1):
    """Return the log and the .dat file."""
    with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
        log = execute(ccx, folder, name, deck, threads)
        return log, Path(folder, f"{name}.dat").read_text()


def rejected(ccx, name, deck, message):
    """Check that ccx stops with exit code 201 and this message."""
    with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
        Path(folder, f"{name}.inp").write_text(deck)
        result = subprocess.run([str(ccx), name], cwd=folder, text=True,
                                capture_output=True, timeout=60)
    assert result.returncode == 201 and message in result.stdout, (
        f"{name}: exit code {result.returncode}\n" + result.stdout[-600:])


def numbers(text):
    return [float(x) for x in re.findall(NUMBER, text, re.I)]


def node(dat, number):
    """Return the values of a node in every block of the .dat file."""
    return [numbers(line) for line in re.findall(
        rf"^ +{number}( +{NUMBER}.*)$", dat, re.M)]


def close(actual, expected, tolerance, what):
    assert math.isclose(actual, expected, rel_tol=tolerance), \
        f"{what}: {actual}, expected {expected}"


def merged_matrix(ccx):
    """Patch 05: unsymmetric *UNCOUPLED TEMPERATURE-DISPLACEMENT (PaStiX)."""
    for name, force in (("two_cubes_friction", -22860.),
                        ("two_cubes_silent", -29436.3)):
        dat = results(ccx, name)[1]
        close(numbers(dat.split("total force")[-1].split("\n\n")[1])[-1],
              force, 1e-4, name)
    dat = results(ccx, "four_cubes_gas")[1]
    for number, value in ((903, 278.4615), (905, 258.5799), (907, 240.2276),
                          (909, 223.2870)):
        close(node(dat, number)[-1][0], value, 1e-5, f"gas, node {number}")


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


def section_flux(ccx):
    """Patch 21, #70: *SECTION PRINT,FLUX with orthotropic conductivity."""
    def check(dat, expected, what):
        for face, value in zip("XYZ", expected):
            block = dat.split(f"total surface flux (q) for set {face}P ")[1]
            close(numbers(block.split("\n\n")[1])[0], value, 1e-5,
                  f"{what}, face {face}")

    deck = (DECKS / "flux_orthotropic.inp").read_text()
    check(results(ccx, "flux_orthotropic")[1], (-1.535898, -12.26795, 60.),
          "orthotropic")
    # all six constants, in global axes and proportional to the temperature
    k11, k22, k33, k12, k13, k23 = constants = (12.5, 17.5, 50., -4., 3., 5.)
    table = "".join(", ".join(str(k * t / 100.) for k in constants)
                    + f", {t}\n" for t in (50., 150.))
    for old, new in (("TYPE=ORTHO\n10., 20., 50.\n", "TYPE=ANISO\n" + table),
                     (", ORIENTATION=OR\n", "\n"),
                     ("8, 11, 11, 99\n", "8, 11, 11, 99\n7, 11, 11, 99.62\n")):
        assert deck.count(old) == 1, old
        deck = deck.replace(old, new)
    x, y, z = 10., 20., -30.  # temperature gradient
    # area 0.04; mean temperatures of the faces 101, 102 and 97
    check(results(ccx, "flux_anisotropic", deck)[1],
          (-.04 * 1.01 * (k11 * x + k12 * y + k13 * z),
           -.04 * 1.02 * (k12 * x + k22 * y + k23 * z),
           -.04 * .97 * (k13 * x + k23 * y + k33 * z)), "anisotropic")


def cfd_threads(ccx):
    """Patch 28: *CFD with several threads."""
    iterations = []
    for threads in (1, 2, 4):
        dat = results(ccx, "two_walls", threads=threads)[1]
        for number, value in ((1, -3.), (401, 1.), (402, 3.), (403, 1.),
                              (404, 3.)):
            close(node(dat, number)[-1][0], value, 1e-5,
                  f"two_walls, {threads} threads, node {number}")
        with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
            execute(ccx, folder, "couette_flow", threads=threads)
            last = Path(folder, "couette_flow.fcv").read_text().splitlines()[-1]
            iterations.append(int(last.split()[0]))
    assert len(set(iterations)) == 1, f"couette_flow, iterations: {iterations}"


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


def blank_name(ccx):
    """Patch 07, #54: blanks in the job name."""
    with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
        other = Path(folder, "my.frd")
        other.write_text("keep")
        execute(ccx, folder, "my bar", (DECKS / "four_increments.inp").read_text())
        assert other.exists() and other.read_text() == "keep", "my.frd changed"
        for end in "dat", "sta", "cvg", "frd":
            assert Path(folder, f"my bar.{end}").exists(), f"my bar.{end}"
        assert not Path(folder, "my.dat").exists(), "my.dat written"


def sdv_frequency(ccx):
    """Patch 38, PR #234: state variables in *FREQUENCY."""
    with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
        execute(ccx, folder, "sdv_frequency")
        frd = Path(folder, "sdv_frequency.frd").read_text()
    blocks = re.findall(r"^ -4  SDV.*?^ -3", frd, re.M | re.S)
    assert len(blocks) == 4, f"{len(blocks)} blocks with SDV"
    for block in blocks:
        values = [(float(a), float(b)) for a, b in re.findall(
            r"^ -1.{10}(.{12})(.{12})", block, re.M)]
        for column, limits in enumerate(((3., 8.), (-4., 26.))):
            found = [v[column] for v in values]
            for actual, expected in zip((min(found), max(found)), limits):
                close(actual, expected, 1e-3, "SDV")


def forces(dat):
    """Return time and normal force of each "total force" block."""
    return [(float(t), numbers(line)[2]) for t, line in re.findall(
        r"total force.* time +(\S+)\n\n(.*)", dat)]


def tabular_contact(ccx):
    """Patch 47, PR #205, #316: TABULAR laws, surface to surface."""
    close(abs(forces(results(ccx, "tabular_pressure")[1])[-1][1]), 60., 1e-4,
          "force")
    for name in "tabular_conductance", "long_conductance_table":
        dat = results(ccx, name)[1]
        close(abs(numbers(dat.split("total heat")[-1])[1]), 3333.333, 1e-4, name)
    close(abs(forces(results(ccx, "cut_face")[1])[-1][1]), 122.34, 1e-3,
          "cut face")
    close(numbers(results(ccx, "energy_past_table")[1])[-1], 0.17, 1e-4,
          "contact energy")


def first_step_contact(ccx):
    """Patch 47: surface to surface contact during the first step."""
    for time, force in forces(results(ccx, "four_increments")[1]):
        close(force, 50.4 * time, 1e-3, f"force at {time}")
    dat = results(ccx, "friction_after_pressing")[1]
    line = re.search(r"total force.* time +0.1000000E\+01\n\n(.*)", dat)[1]
    close(numbers(line)[0], -1.4, 2e-3, "friction force")
    # a ramped clearance must not be added again after a cutback
    with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
        execute(ccx, folder, "clearance_cutback")
        dat = Path(folder, "clearance_cutback.dat").read_text()
        sta = Path(folder, "clearance_cutback.sta").read_text()
    assert re.search(r"^ +\d+ +\d+ +\d+U", sta, re.M), "no cutback"
    for time, force in forces(dat):
        close(force, 50.4 * time, 1e-3, f"clearance, force at {time}")


def beam_held(ccx):
    """Patch 03, #387, #311, #339, #83: linear equations on a rigid body."""
    close(node(results(ccx, "beam_held")[1], 11)[-1][1], 0.2079, 2e-3, "U2")


def edge_coupling(ccx):
    """Patch 09, #207: *COUPLING on the edge of plane elements and shells."""
    close(node(results(ccx, "coupling_plane")[1], 52)[-1][0], 0.01, 1e-5,
          "plane elements")
    steps = node(results(ccx, "coupling_shell")[1], 403)
    for values, direction, expected in zip(steps, (0, 2, 2, 1),
                                           (0.001, 0.040002, -0.06, 0.006),
                                           strict=True):
        close(values[direction], expected, 1e-4, f"shell, U{direction + 1}")
    # a native shell has no usable face: the force must not be lost silently
    rejected(ccx, "coupling_native", """*NODE, NSET=ALL
1, 0, 0, 0
2, 1, 0, 0
3, 0, 1, 0
9, 0.3, 0.3, 0
*USER ELEMENT, TYPE=US3, NODES=3, INTEGRATION POINTS=3, MAXDOF=6
*ELEMENT, TYPE=US3, ELSET=E
1, 1, 2, 3
*USER SECTION, ELSET=E, MATERIAL=M, CONSTANTS=1
0.1
*MATERIAL, NAME=M
*ELASTIC
1000, 0
*SURFACE, NAME=S
1, S1
*COUPLING, REF NODE=9, SURFACE=S, CONSTRAINT NAME=C
*DISTRIBUTING
1, 3
*BOUNDARY
1, 1, 6
*STEP
*STATIC
*CLOAD
9, 3, 1
*END STEP
""", "cannot be used in a coupling")


def plane_tie(ccx):
    """Patch 10, #174, #34: *TIE with slave faces on plane elements."""
    dat = results(ccx, "tie_plane_steps")[1]
    for number, steps in ((1008, (0.002, 0.0015, 0.002)),
                          (1003, (0.001, 0.0015, 0.001))):
        local = number == 1003
        for values, expected in zip(node(dat, number), steps, strict=True):
            close(values[0 if local else 1], expected, 1e-6, f"node {number}")
    for line, expected in zip(re.findall(r"total force.*\n\n(.*)", dat),
                              (-1., -1.5, -1.), strict=True):
        close(numbers(line)[1], expected, 1e-6, "force at the base")


def common_nodes(ccx):
    """Patch 26, #288: *TIE with common nodes or in both directions."""
    for name in "tie_common", "tie_reversed":
        close(node(results(ccx, name)[1], 25)[-1][2], 0.002, 1e-6, name)
    log = results(ccx, "tie_common")[0]
    assert re.search(r"gentiedmpc: +2 +slave nodes", log), "no warning"
    deck = (DECKS / "tie_common.inp").read_text()
    deck, count = re.subn(r"(\*TIE.*\n) *(\w+) *, *\w+", r"\1\2, \2", deck)
    assert count == 1
    rejected(ccx, "tie_same", deck, "are the same surface")


def equations_between_steps(ccx):
    """Patch 12, #226, #325: equations on rigid bodies in several steps."""
    dat = results(ccx, "rigid_equation")[1]
    for number in (2, 21, 27):
        u = node(dat, number)[-1]
        close(u[0], 10. * (math.cos(1.) - 1.), 1e-6, f"U1, node {number}")
        close(u[2], 10. * math.sin(1.), 1e-6, f"U3, node {number}")

    # *FREQUENCY after a large rotation, also with a restart in between: the
    # same as without the first step
    def frequency(dat):
        return float(re.search(r"^ +1 +(\S+)", dat, re.M)[1])

    deck = (DECKS.parents[1] / "test" / "rigidturned.inp").read_text()
    model, turn, modes = re.split(r"(?=^\*STEP)", deck, flags=re.M)
    alone = model + modes.replace(
        "*END STEP", "*BOUNDARY\n900,1,3\n901,1,3\n*END STEP")
    expected = frequency(results(ccx, "modes_alone", alone)[1])
    close(frequency(results(ccx, "modes_turned", deck)[1]), expected, 1e-6,
          "after NLGEOM")
    with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
        execute(ccx, folder, "first",
                model + turn.replace("*STATIC", "*RESTART,WRITE\n*STATIC"))
        Path(folder, "first.rout").rename(Path(folder, "second.rin"))
        execute(ccx, folder, "second", "*RESTART,READ\n" + modes)
        close(frequency(Path(folder, "second.dat").read_text()), expected,
              1e-6, "after restart")
    for name, value in (("static_explicit", 2.93793e-3),
                        ("static_dynamic", 4e-3)):
        dat = results(ccx, name)[1]
        for number in (9, 109):
            close(node(dat, number)[-1][0], value, 1e-5, f"{name}, {number}")


def moments_in_steps(ccx):
    """Patch 14, #247: moments on an inclined shell in several steps."""
    deck = (DECKS.parents[1] / "test" / "shellobmom.inp").read_text()
    single = re.split(r"(?=^\*STEP)", deck, flags=re.M)
    rows = node(results(ccx, "shell_steps", deck)[1], 32)
    first = rows[0]
    for row, factor in zip(rows, (1., 2., 1. + math.tan(math.pi / 6.), 1.),
                           strict=True):
        for i in (1, 2):
            close(row[i], factor * first[i], 1e-5, "step")
    # the displacement is normal to the shell and has the value of a beam
    close(first[1], -first[2] * math.tan(math.pi / 6.), 1e-5, "direction")
    # beam: M*cos(30)*L**2/(2*E*I) normal to the shell, a little less because
    # of Poisson's ratio at the support
    normal = math.cos(math.pi / 6.) * 100. / (2. * 210000. * .5 ** 3 / 12.)
    close(-first[2] / math.cos(math.pi / 6.), normal, .03, "beam")
    # the moments of step 3 alone
    alone = node(results(ccx, "shell_alone", single[0] + single[3])[1], 32)
    close(alone[0][2], rows[2][2], 1e-5, "step 3 alone")


def mean_rotation_memory(ccx):
    """Patch 17, #299: a moment which is new in an NLGEOM step."""
    deck = (DECKS.parents[1] / "test" / "mpcfields.inp").read_text()
    u3 = node(results(ccx, "mpcfields", deck)[1], 21)[-1][2]
    assert -.0435 < u3 < -.0405, u3


def rigid_modal(ccx):
    """Patch 25: rigid bodies in a modal step with PERTURBATION."""
    deck = (DECKS / "rigid_modal.inp").read_text()
    dat = results(ccx, "rigid_modal", deck)[1]
    close(node(dat, 22)[-1][2], node(dat, 101)[-1][2], 1e-6, "second step")
    model, steps = deck.split("*STEP\n", 1)
    dat = results(ccx, "rigid_pert", model + """*STEP,NLGEOM
*STATIC
0.25,1.
*CONTROLS,PARAMETERS=FIELD
1.E-9,1.E-9
*CLOAD
102,2,1.
*NODE PRINT,NSET=OUT
U
*END STEP
*STEP,PERTURBATION
""" + steps.replace("*STEP\n*MODAL", "*STEP,PERTURBATION\n*MODAL"))[1]
    # rigid motion, linear about the static state: du = w x r
    static = dat.index("E I G E N V A L U E")
    x, ref = (node(dat[:static], n)[-1] for n in (22, 101))
    r1, r3 = x[0] - ref[0], -.05 + x[2] - ref[2]
    for step in (-1, -6):
        u, v, w = (node(dat, n)[step] for n in (22, 101, 102))
        close(u[0] - v[0], w[1] * r3, 1e-5, "U1")
        close(u[2] - v[2], -w[1] * r1, 1e-5, "U3")


def native_shell_tie(ccx):
    """*TIE with faces on native shells (US3, US45, S3, S4)."""
    us3 = (DECKS / "tie_native_shell.inp").read_text()

    def replace(deck, pattern, text):
        deck, count = re.subn(pattern, text, deck, flags=re.S)
        assert count == 1, pattern
        return deck

    def surface(deck, lines, kind="ELEMENT"):
        return replace(deck, r"(NAME=SS)\n.*?(?=\*)",
                       rf"\1, TYPE={kind}\n{lines}\n")

    def mitc(deck, name):
        deck = replace(deck, r"\*USER ELEMENT[^\n]*\n", "")
        deck = replace(deck, r"TYPE=US\d+", f"TYPE={name}")
        return replace(deck, r"\*USER SECTION[^\n]*",
                       "*SHELL SECTION,ELSET=ES,MATERIAL=M,FORM=MITC")

    us45 = replace(us3, r"TYPE=US3,NODES=3,INTEGRATION POINTS=3",
                   "TYPE=US45,NODES=4,INTEGRATION POINTS=12")
    us45 = replace(us45, r"TYPE=US3, ELSET=ES\n.*?(?=\*)",
                   "TYPE=US45, ELSET=ES\n11,11,12,13,14\n12,12,15,16,13\n")
    triangles = "11, S1\n12, S1", "11, SPOS\n12, SPOS", "11, S3\n12, S4"
    quads = "11, S1", "11, SPOS", "11, S3\n11, S5"
    for name, deck, surfaces in (("US3", us3, triangles),
                                 ("US45", us45, quads),
                                 ("S3", mitc(us3, "S3"), triangles),
                                 ("S4", mitc(us45, "S4"), quads)):
        # the shell as master: the same result, since the nodes coincide
        reverse = replace(deck, r"\nSS, MM\n", "\nMM, SS\n")
        both = "\\n".join((surfaces[0], surfaces[1]))
        models = [(f"{name}, slave {lines.split()}", surface(deck, lines))
                  for lines in surfaces]
        models += [(f"{name}, master {lines.split()}", surface(reverse, lines))
                   for lines in (*surfaces[:2], both)]
        reference = results(ccx, "nodes",
                            surface(deck, "11\n12\n13\n14", "NODE"))[1]
        for what, model in models:
            dat = results(ccx, "faces", model)[1]
            for number in (5, 11, 13, 15, 16):
                actual, = node(dat, number)
                expected, = node(reference, number)
                assert max(map(abs, expected)) < 1., f"{name}: reference"
                for a, b in zip(actual, expected, strict=True):
                    assert abs(a - b) < 1e-8, f"{what}: {actual}, {expected}"
            force = numbers(dat.split("total force")[1].split("\n\n")[1])
            for a, b in zip(force, (-2., 0., -1.), strict=True):
                assert abs(a - b) < 1e-4, f"{what}: reaction {force}"
        # a slave node within a master face: the displacements of the corners
        # are interpolated with the shape functions of the shell
        x, y = 0.6, 0.3
        inside = replace(reverse, r"\n7,1,1,1\n", f"\n7,{x},{y},1\n")
        inside = replace(inside, r"\n6,1,0,1\n", "\n6,0.6,0,1\n")
        dat = results(ccx, "inside", inside)[1]
        weights = ((1 - x, x - y, y, 0.) if name in ("US3", "S3") else
                   ((1 - x) * (1 - y), x * (1 - y), x * y, (1 - x) * y))
        corners = [node(dat, number)[0] for number in (11, 12, 13, 14)]
        for i, actual in enumerate(node(dat, 7)[0][:3]):
            expected = sum(w * c[i] for w, c in zip(weights, corners))
            assert abs(actual) > 1e-6 and abs(actual - expected) < 1e-7, (
                f"{name}, node within a face: {actual}, {expected}")
    edge = replace(us3, r"\nSS, MM\n", "\nMM, SS\n")
    rejected(ccx, "edge_master", surface(edge, "11, S3"),
             "cannot be used as master")
    rejected(ccx, "no_face", surface(us3, "11, S6"), "has no face")
    spring = us3.replace("*SOLID SECTION", "*ELEMENT, TYPE=SPRINGA, ELSET=EF\n"
                         "21,15,16\n*SPRING, ELSET=EF\n\n1.\n*SOLID SECTION")
    rejected(ccx, "spring", surface(spring, "21, S1"),
             "has no faces which can be tied")


def shell_ring(count, quarter):
    """Pinched ring of flat S4 elements, count of them in each quarter."""
    total = count if quarter else 4 * count
    rings = count + 1 if quarter else total
    text = "*NODE,NSET=NALL\n"
    for i in range(rings):
        angle = math.pi / 2. * i / count
        for j in (0, 1):
            text += (f"{2 * i + j + 1},{50. * math.cos(angle):.10f},"
                     f"{50. * math.sin(angle):.10f},{10. * j}\n")
    text += "*ELEMENT,TYPE=S4,ELSET=E\n"
    for i in range(total):
        a, b = 2 * i + 1, 2 * ((i + 1) % rings) + 1
        text += f"{i + 1},{a},{b},{b + 1},{a + 1}\n"
    top, side, bottom = 2 * count + 1, 4 * count + 1, 6 * count + 1
    text += ("*MATERIAL,NAME=M\n*ELASTIC\n210000.,0.3\n"
             "*SHELL SECTION,ELSET=E,MATERIAL=M\n1.\n"
             "*BOUNDARY\nNALL,3,3\n")
    load = ""
    for j in (0, 1):
        text += f"{top + j},1,1\n{1 + j},2,2\n"
        if quarter:
            text += f"{top + j},5,6\n{1 + j},4,4\n{1 + j},6,6\n"
            load += f"{top + j},2,-2.5\n"
        else:
            text += f"{side + j},2,2\n"
            load += f"{top + j},2,-5.\n{bottom + j},2,5.\n"
    return (text + "*STEP\n*STATIC\n*CLOAD\n" + load
            + "*NODE PRINT,NSET=NALL\nU\n*END STEP\n")


def shell_symmetry(ccx):
    """Patch 15, #64: two rotations held on a symmetry plane of a shell."""
    full = results(ccx, "ring_full", shell_ring(4, False))[1]
    quarter = results(ccx, "ring_quarter", shell_ring(4, True))[1]
    for number, i in ((9, 1), (1, 0)):
        close(node(quarter, number)[0][i], node(full, number)[0][i], 1e-5,
              f"node {number}")


def bent_beam(theta, load, section="RECT", angle=30., nlgeom=True):
    """Cantilever, length 100, section turned by angle, tip rotation theta."""
    width, young = 4., 210000.
    a = math.radians(angle)
    text = "*NODE,NSET=NALL\n" + "".join(
        f"{i + 1},{5. * i},0.,0.\n" for i in range(21))
    text += "*ELEMENT,TYPE=B32R,ELSET=E\n" + "".join(
        f"{i + 1},{2 * i + 1},{2 * i + 2},{2 * i + 3}\n" for i in range(10))
    text += (f"*MATERIAL,NAME=M\n*ELASTIC\n{young},0.\n"
             f"*BEAM SECTION,ELSET=E,MATERIAL=M,SECTION={section}\n"
             f"{width},{width}\n0.,{math.cos(a)},{math.sin(a)}\n"
             "*NSET,NSET=TIP\n21\n*BOUNDARY\n1,1,6\n"
             + ("*STEP,NLGEOM,INC=200\n*STATIC\n0.1,1.\n" if nlgeom
                else "*STEP\n*STATIC\n"))
    if load == "moment":
        text += f"*CLOAD\n21,6,{young * width ** 4 / 12. * theta / 100.}\n"
    else:
        text += f"*BOUNDARY\n21,6,6,{theta}\n"
    return text + "*NODE PRINT,NSET=TIP\nU\n*END STEP\n"


def beam_sections(ccx):
    """Patch 16, #124: moment and rotation on beams with a turned section."""
    for load in ("moment", "rotation"):
        for theta, nlgeom in ((.01, False), (1., True)):
            # circular arc, in the plane of the moment
            arc = ((100. * (math.sin(theta) / theta - 1.),
                    100. * (1. - math.cos(theta)) / theta) if nlgeom
                   else (0., 50. * theta))
            u = node(results(ccx, "bent_beam", bent_beam(
                theta, load, nlgeom=nlgeom))[1], 21)[-1]
            for value, expected in zip(u, arc + (0.,)):
                assert abs(value - expected) < .002 * arc[1], (
                    f"{load}, {theta}: {u}, expected {arc}")


def restart_moments(ccx):
    """Patch 23: restart with moments and with axisymmetric elements."""
    for name in ("beamrot", "axirs"):
        write, read = ((DECKS.parents[1] / "test" / f"{name}{x}.inp")
                       .read_text() for x in ("write", "read"))
        with tempfile.TemporaryDirectory(prefix="ccx_decks_") as folder:
            execute(ccx, folder, "first", write)
            Path(folder, "first.rout").rename(Path(folder, "second.rin"))
            execute(ccx, folder, "second", read)
            one, two = (Path(folder, f"{x}.dat").read_text().split(
                "displacements")[-1].split("total")[0]
                for x in ("first", "second"))
        one, two = (re.findall(r"^ +\d+ .*$", x, re.M) for x in (one, two))
        assert len(one) == len(two) > 5, f"{name}: {len(one)}, {len(two)}"
        for a, b in zip(one, two):
            for x, y in zip(numbers(a), numbers(b)):
                assert abs(x - y) < 1e-7, f"{name}: {a}, {b}"


def dynamic_after_static(ccx):
    """Patch 30, #287, #289: *DYNAMIC with held rotations and moments."""
    def displacements(name, number):
        dat = results(ccx, name)[1]
        return [numbers(row) for block in dat.split("displacements")[1:]
                for row in re.findall(rf"^ +{number}( .*)$",
                                      block.split("total")[0], re.M)]

    for number in range(1, 6):
        close(displacements("beam_moved_then_dynamic", number)[-1][0], 1.,
              1e-6, f"moved, node {number}")
    rows = displacements("beam_loaded_then_dynamic", 5)
    close(rows[0][1], .1916, 2e-3, "static")
    for row in rows[1:]:
        close(row[1], rows[0][1], 1e-5, "loaded")
    close(displacements("beam_turned_in_dynamic", 11)[-1][1],
          100. * math.sin(.2), 1e-4, "turned")
    for row in displacements("shell_static_dynamic_amplitude", 3):
        close(row[2], .26146, 1e-5, "shell")
    rows = [u for number in range(1, 12) for u in
            displacements("beam_offset_joint_dynamic", number)]
    assert rows and all(len(u) >= 3 and max(map(abs, u)) < .05
                        for u in rows), "joint with offset"


def round_beam(ccx):
    """Patch 53: prescribed and held rotations of round beams."""
    test = DECKS.parents[1] / "test"
    dat = results(ccx, "round_held", (test / "beamcirchold.inp").read_text())
    # from theory, with the bending stiffness of a circle
    close(node(dat[1], 6)[-1][1], .2055, .03, "torsion held")
    dat = results(ccx, "round_turned", (test / "beamcircrot.inp").read_text())
    close(node(dat[1], 11)[-1][1], 1., 1e-3, "turned")


def initial_velocity(ccx):
    """Patch 19, #63: initial velocity of a shell."""
    dat = results(ccx, "velocity_shell")[1]
    for number in range(1, 5):
        for actual, expected in zip(node(dat, number)[0], (.005, -.01, .02)):
            close(actual, expected, 1e-4, f"node {number}")


def flat_mesh(kind, count, tail):
    """A square of 2 x 2, thickness .1, density 1: the mass is .4."""
    def number(i, j):
        return i * (count + 1) + j + 1

    step = 2. / count
    nodes = "".join(f"{number(i, j)},{i*step-1},{j*step-1},0\n"
                    for i in range(count + 1) for j in range(count + 1))
    cells = [(number(i, j), number(i + 1, j), number(i + 1, j + 1),
              number(i, j + 1)) for i in range(count) for j in range(count)]
    section = "SHELL" if kind[0] == "S" else "MEMBRANE"
    return ("*NODE,NSET=NALL\n" + nodes + f"*ELEMENT,TYPE={kind},ELSET=E\n"
            + "".join(f"{e},{','.join(map(str, c))}\n"
                      for e, c in enumerate(cells, 1))
            + "*MATERIAL,NAME=M\n*ELASTIC\n1e5,0\n*DENSITY\n1\n"
            + f"*{section} SECTION,ELSET=E,MATERIAL=M\n.1\n" + tail)


def explicit_forces(ccx):
    """Patches 20, 24: nodal forces on shells, membranes and beams, explicit."""
    dat = results(ccx, "free_s8r_explicit")[1]
    rows = [node(dat, number)[-1][0] for number in range(1, 9)]
    close(sum(rows) / 8, .0125, 1e-2, "S8R")
    # membranes: every element has its own section in a common node
    for kind in ("S4", "M3D4"):
        load = "".join(f"{n},3,{w}\n" for n, w in zip(
            range(1, 10), (.0625, .125, .0625, .125, .25, .125,
                           .0625, .125, .0625)))
        dat = results(ccx, f"free_{kind}", flat_mesh(
            kind, 2, "*STEP,NLGEOM,INC=100000\n*DYNAMIC,EXPLICIT\n"
            "1e-3,.1,1e-8,1e-3\n*CLOAD\n" + load
            + "*NODE PRINT,NSET=NALL,FREQUENCY=100000\nU\n*END STEP\n"))[1]
        for number in range(1, 10):
            close(node(dat, number)[-1][2], .0125, 1e-3,
                  f"{kind}, node {number}")
    rows = node(results(ccx, "beam_static_explicit")[1], 17)
    # from theory: static, after half a period and after one period
    for row, expected in zip((rows[0], rows[1], rows[-1]),
                             (-1.9196, -5.67, -1.92)):
        close(row[2], expected, .02, "beam")


def rigid_shells(ccx):
    """Patch 20, #59: rigid bodies of shells and membranes."""
    dat = results(ccx, "rigid_shell_explicit")[1]
    close(node(dat, 901)[-1][0], .0125, 1e-3, "explicit")
    body = ("*NODE\n901,0,0,0\n902,0,0,0\n*NSET,NSET=R\n901,\n"
            "*RIGID BODY,ELSET=E,REF NODE=901,ROT NODE=902\n*BOUNDARY\n"
            "901,3,3\n902,1,3\n*STEP,NLGEOM,INC=100000\n"
            "*DYNAMIC,EXPLICIT\n1e-3,.1,1e-8,1e-3\n*CLOAD\n901,1,1.\n"
            "*NODE PRINT,NSET=R,FREQUENCY=100000\nU\n*END STEP\n")
    dat = results(ccx, "rigid_membrane", flat_mesh("M3D4", 2, body))[1]
    close(node(dat, 901)[-1][0], .0125, 1e-3, "membrane")
    rejected(ccx, "block_plane_explicit",
             (DECKS / "block_plane_explicit.inp").read_text(),
             "the explicit dynamic solution is not")

    # strip of 20 elements, moment .5 at the rotational node: the last four
    # elements, or only the nodes at the end, or a beam, in the rigid body
    def strip(kind, members):
        beam = kind == "B31"
        width = (0.,) if beam else (-.5, .5)
        k = len(width)
        nodes = "".join(f"{k*i+j+1},{i*.5},{y},0\n" for i in range(21)
                        for j, y in enumerate(width))
        cells = "".join(
            f"{i+1},{i+1},{i+2}\n" if beam else
            f"{i+1},{2*i+1},{2*i+3},{2*i+4},{2*i+2}\n" for i in range(20))
        section = ("*BEAM SECTION,ELSET=E,MATERIAL=M,SECTION=RECT\n1,.1\n"
                   "0,1,0\n" if beam else
                   "*SHELL SECTION,ELSET=E,MATERIAL=M\n.1\n")
        return ("*NODE\n" + nodes + "901,9,0,0\n902,9,0,0\n"
                f"*ELEMENT,TYPE={kind},ELSET=E\n" + cells
                + "*ELSET,ELSET=BODY\n17,18,19,20\n"
                + f"*NSET,NSET=EDGE\n{','.join(str(20*k+j+1) for j in range(k))},\n"
                + "*NSET,NSET=R\n901,902\n"
                + "*MATERIAL,NAME=M\n*ELASTIC\n1e6,0\n" + section
                + f"*RIGID BODY,{members},REF NODE=901,ROT NODE=902\n"
                + "*BOUNDARY\n1,1,6\n" + ("" if beam else "2,1,6\n")
                + "*STEP,NLGEOM\n*STATIC\n*CLOAD\n902,2,-.5\n"
                + "*NODE PRINT,NSET=R\nU\n*END STEP\n")

    dat = results(ccx, "strip", strip("S4", "ELSET=BODY"))[1]
    close(node(dat, 901)[-1][2], .24, 5e-3, "deflection")
    close(node(dat, 902)[-1][1], -.048, 1e-2, "rotation")
    rejected(ccx, "strip_edge", strip("S4", "NSET=EDGE"),
             "be connected by a hinge")
    rejected(ccx, "strip_beam", strip("B31", "ELSET=BODY"),
             "belongs to beam element")


def eigenvalues(dat):
    """Return the eigenvalues of the first *FREQUENCY step."""
    table = dat.split("E I G E N V A L U E   O U T P U T")[1]
    table = re.split("P A R T I C|E F F E C T", table)[0]
    return [float(x) for x in re.findall(rf"^ +\d+ +({NUMBER}) ", table,
                                         re.M | re.I)]


def missing_modes(ccx):
    """Patch 27: double, shifted and infinite eigenvalues in *FREQUENCY.

    The values are from LAPACK with the matrices of SOLVER=MATRIXSTORAGE.
    """
    deck = (DECKS / "double_modes.inp").read_text()
    # soft material: both eigenvalues are far below the first shift, 1
    soft = deck.replace("210000., 0.3", "210000.E-9, 0.3")
    assert soft != deck
    for name, text, value in (("double", deck, 1.0780925e8),
                              ("soft", soft, 1.0780925e-1)):
        log, dat = results(ccx, name, text)
        found = eigenvalues(dat)
        assert len(found) == 2, f"{name}: {found}"
        for x in found:
            close(x, value, 1e-5, name)
        assert "none is missing" in log or "not proven" in dat, name
    found = eigenvalues(results(ccx, "singular_mass")[1])
    assert len(found) == 2, f"singular mass: {found}"
    close(found[0], 1.8477079e11, 1e-5, "singular mass, 1")
    close(found[1], 6.2767677e12, 1e-5, "singular mass, 2")


TESTS = (merged_matrix, coriolis, truss_supports, section_flux, cfd_threads,
         wave_speed, elset_end, heated_buckling, contact_increment, restart_dynamic,
         matrix_storage,
         blank_name, sdv_frequency, tabular_contact, first_step_contact,
         beam_held, edge_coupling, plane_tie, common_nodes,
         equations_between_steps, moments_in_steps, mean_rotation_memory,
         rigid_modal, native_shell_tie,
         shell_symmetry, beam_sections, restart_moments, dynamic_after_static,
         round_beam, initial_velocity, explicit_forces, rigid_shells,
         missing_modes)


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
