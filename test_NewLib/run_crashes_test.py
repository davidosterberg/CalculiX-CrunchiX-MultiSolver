#!/usr/bin/env python3
"""Regression tests for upstream crashes (segmentation fault, abort).

Issue numbers refer to https://github.com/Dhondtguido/CalculiX/issues. The
expected values are exact solutions, or come from a model without the critical
feature.
"""
import argparse
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re

from run_silent_results_test import close, execute

ELASTIC = "*ELASTIC\n210000.,0.3\n"
MATERIALS = {
    "plastic": ELASTIC + "*PLASTIC\n250.,0.\n1250.,0.1\n",
    "kinematic": ELASTIC + "*PLASTIC,HARDENING=KINEMATIC\n250.,0.\n1250.,0.1\n",
    "creep": ELASTIC + "*CREEP,LAW=TIME\n1.E-12,1.,0.\n",
    "Mohr-Coulomb": ELASTIC + ("*MOHR COULOMB\n30.,0.\n"
                               "*MOHR COULOMB HARDENING\n100.,0.\n"),
    "user material": "*USER MATERIAL,CONSTANTS=2\n210000.,0.3\n"}
STRESS = "*EL PRINT,ELSET=E\nS\n*EL FILE\nS,E\n"
ENERGY = "*EL PRINT,ELSET=E\nS,ENER\n*EL FILE\nS,ENER\n"
STATE = "*EL PRINT,ELSET=E\nS\n*EL FILE\nS,SDV,PEEQ\n"
FORCE = "*NODE PRINT,NSET=BOTTOM\nRF\n*NODE FILE\nU,RF\n"


def column(material):
    """A column of three elements, clamped at z = 0."""
    nodes = [(x, y, z) for z in (0., 2., 4., 6.)
             for x, y in ((0., 0.), (1., 0.), (1., 1.5), (0., 1.5))]
    text = "*NODE,NSET=NALL\n" + "".join(
        f"{i},{x},{y},{z}\n" for i, (x, y, z) in enumerate(nodes, 1))
    text += "*ELEMENT,TYPE=C3D8,ELSET=E\n" + "".join(
        f"{i + 1}," + ",".join(str(4 * i + k) for k in range(1, 9)) + "\n"
        for i in range(3))
    # the name selects the user material subroutine
    name = "LIN_ISO_EL" if "USER" in material else "M"
    return text + (
        "*NSET,NSET=BOTTOM\n1,2,3,4\n*NSET,NSET=TOP\n13,14,15,16\n"
        f"*MATERIAL,NAME={name}\n{material}*DENSITY\n7.8E-9\n"
        f"*SOLID SECTION,ELSET=E,MATERIAL={name}\n*BOUNDARY\nBOTTOM,1,3\n")


def numbers(text):
    """Return all real numbers of a .dat file (also those without an E)."""
    return [float(x) for x in re.findall(r"-?\d\.\d+E?[+-]\d+",
                                         re.sub(r"(\d)([+-]\d{3})\b",
                                                r"\1E\2", text))]


def linear_steps():
    """Steps in which all materials are linear elastic."""
    modes = "*STEP\n*FREQUENCY,STORAGE=YES\n4\n{}*END STEP\n"
    spin = "*DLOAD\nE,CENTRIF,1.E4,0.,0.,0.,0.,0.,1.\n"
    push = "*CLOAD\nTOP,3,-1.\n"
    steps = {"no analysis": "*STEP\n*NO ANALYSIS\n*END STEP\n"}
    for name, output in (("stress", STRESS), ("energy", ENERGY),
                         ("state", STATE), ("force", FORCE)):
        steps[f"buckle, {name}"] = (
            f"*STEP\n*BUCKLE\n1\n{push}{output}*END STEP\n")
        steps[f"perturbation, {name}"] = (
            f"*STEP,PERTURBATION\n*STATIC\n{push}{output}*END STEP\n")
        steps[f"modal dynamic, {name}"] = modes.format("") + (
            "*STEP\n*MODAL DYNAMIC\n0.001,0.01\n*CLOAD\n7,1,1.\n"
            f"{output}*END STEP\n")
        steps[f"steady state, {name}"] = modes.format("") + (
            "*STEP\n*STEADY STATE DYNAMICS\n10.,1000.,3\n*CLOAD\n7,1,1.\n"
            f"{output}*END STEP\n")
        steps[f"complex frequency, {name}"] = modes.format(spin) + (
            f"*STEP\n*COMPLEX FREQUENCY,CORIOLIS\n2\n{spin}{output}*END STEP\n")
    return steps


def compare(actual, expected, tolerance, what):
    actual, expected = numbers(actual), numbers(expected)
    assert len(actual) == len(expected), (
        f"{what}: {len(actual)} values, expected {len(expected)}")
    scale = max(map(abs, expected), default=0.)
    error = max((abs(a - b) for a, b in zip(actual, expected)), default=0.)
    assert error <= tolerance * scale, f"{what}: error {error}, scale {scale}"


def materials_in_linear_steps(ccx):
    """#285: nonlinear materials in linear procedures behave elastically."""
    steps = linear_steps()
    jobs = {(m, s): column(MATERIALS.get(m, ELASTIC)) + steps[s]
            for m in ("elastic", *MATERIALS) for s in steps}
    with ThreadPoolExecutor(8) as pool:
        files = dict(zip(jobs, pool.map(lambda d: execute(ccx, d),
                                        jobs.values())))
    for (material, step), dat in files.items():
        compare(dat, files["elastic", step], 1e-7, f"{material}, {step}")


def state_after_linear_steps(ccx):
    """#285: a linear step keeps the plastic strains for the next steps."""
    def push(force):
        return ("*STEP,INC=200\n*STATIC\n0.5,1.\n*CLOAD,OP=NEW\n"
                f"TOP,3,{force}\n*DLOAD,OP=NEW\n"
                "*EL PRINT,ELSET=E\nS,PEEQ\n*END STEP\n")

    def last(dat):
        """The last stresses (and strains), without the time in the titles."""
        return re.sub(r" and time .*", "", dat[dat.rindex(" stresses"):])

    steps = {n: s for n, s in linear_steps().items() if "stress" in n}
    elastic = {n: last(execute(ccx, column(ELASTIC) + push(-95.) + steps[n]))
               for n in steps if n.split(",")[0] in (
                   "buckle", "perturbation", "modal dynamic")}
    for material in ("plastic", "kinematic"):
        # the yield force is 250 * 1.5 / 4 = 93.75 per node
        first = column(MATERIALS[material]) + push(-95.)
        expected = last(execute(ccx, first + push(-96.)))
        strains = numbers(expected[expected.index("plastic strain"):])
        assert max(strains) > 3e-4, f"no plastic strain: {max(strains)}"
        for name, step in steps.items():
            # the plastic strains are not part of the linear response; the
            # preload, and therefore its stress stiffness, differs slightly
            if name in elastic:
                compare(last(execute(ccx, first + step)), elastic[name], 3e-3,
                        f"{material}, response of {name}")
            dat = execute(ccx, first + step + push(-96.))
            compare(last(dat), expected, 1e-4, f"{material}, after {name}")


SHELL = """*NODE
1,0,0,0
2,0,0.1,0
3,0.1,0,0
4,0.1,0.1,0
5,0.2,0,0
6,0.2,0.1,0
7,0.3,0,0
8,0.3,0.1,0
9,0.4,0,0
10,0.4,0.1,0
11,0.5,0,0
12,0.5,0.1,0
*ELEMENT,TYPE=S4,ELSET=P
1,1,3,4,2
2,3,5,6,4
3,5,7,8,6
4,7,9,10,8
5,9,11,12,10
*MATERIAL,NAME=M
*ELASTIC
2e5,0.3
*DENSITY
1e-3
*SHELL SECTION,ELSET=P,MATERIAL=M
0.01
*NSET,NSET=OUT
11
"""
# a soft beam makes knots of the nodes 11 and 12
KNOTS = """*ELEMENT,TYPE=B31,ELSET=K
6,11,12
*MATERIAL,NAME=MK
*ELASTIC
0.2,0.3
*DENSITY
1e-12
*BEAM SECTION,ELSET=K,MATERIAL=MK,SECTION=RECT
0.01,0.01
0.,0.,1.
"""


def modal_dynamic_with_mpcs(ccx):
    """#299: *MODAL DYNAMIC with nonlinear MPC's (shells, rigid bodies)."""
    clamped = "*BOUNDARY\n1,1,6\n2,1,6\n"
    held = "*BOUNDARY\n1,1,3\n2,1,3\n3,1,3\n4,1,3\n"
    load = ("*CLOAD\n11,{0},{1}\n*NODE PRINT,NSET=OUT\nU\n*END STEP\n")
    for name, model, direction in (
            ("clamped shell", SHELL + clamped, 3),
            ("held shell", SHELL + held, 3),
            ("moment", SHELL + held, 5),
            ("knots", SHELL + KNOTS + held, 3),
            ("knot equation", SHELL + KNOTS
             + "*EQUATION\n2\n11,4,1.,12,4,-1.\n" + held, 3)):
        dat = execute(ccx, model + "*STEP\n*FREQUENCY,STORAGE=YES\n4\n"
                      + load.format(direction, 0.)
                      + "*STEP\n*MODAL DYNAMIC\n0.001,0.01\n"
                      + load.format(direction, 1.))
        rows = re.findall(r"displacements.*\n\n\s+11(.*)\n", dat)
        rows = [[float(x) for x in row.split()] for row in rows]
        assert len(rows) == 14, f"{name}: {len(rows)} blocks"
        if direction > 3:
            # the rotation of the modes is not printed
            assert math.isfinite(rows[-1][2]) and rows[-1][2] != 0., name
            continue
        table = dat[:dat.index("P A R T I C I P A T I O N")]
        omegas = [float(x) for x in re.findall(
            r"^ +\d+ +\S+ +(\S+) +\S+ +\S+ *$", table, re.M)]
        assert len(omegas) == 4, f"{name}: {omegas}"
        # response to a constant load: superposition of the modes
        expected = sum((row[2] / omega) ** 2 * (1. - math.cos(.01 * omega))
                       for omega, row in zip(omegas, rows))
        close(rows[-1][2], expected, 1e-5, name)


def block(first, size, count, bottom, top):
    """Nodes and elements (from number first) of a square block."""
    n = count + 1
    nodes = "".join(
        f"{first + i + n * (j + n * k)},{size * i / count},{size * j / count},{z}\n"
        for k, z in enumerate((bottom, top)) for j in range(n) for i in range(n))
    elements = ""
    for j in range(count):
        for i in range(count):
            a = first + i + n * j
            lower = (a, a + 1, a + n + 1, a + n)
            elements += f"{first + i + count * j}," + ",".join(
                map(str, lower + tuple(x + n * n for x in lower))) + "\n"
    return nodes, elements


def large_slave_surfaces(ccx):
    """#317: slave surfaces with more faces than the mesh has."""
    def force(blocks, surfaces, pairs, width):
        text = "*NODE,NSET=NALL\n" + "".join(b[0] for b in blocks)
        for name, b in zip("ABC", blocks):
            text += f"*ELEMENT,TYPE=C3D8,ELSET={name}\n" + b[1]
        text += "*MATERIAL,NAME=M\n*ELASTIC\n1000.,0.\n"
        for name, _ in zip("ABC", blocks):
            text += f"*SOLID SECTION,ELSET={name},MATERIAL=M\n"
        for name, faces in surfaces.items():
            kind = ",TYPE=NODE" if "S" not in faces[0] else ""
            text += f"*SURFACE,NAME={name}{kind}\n" + "\n".join(faces) + "\n"
        text += ("*SURFACE INTERACTION,NAME=SI\n*SURFACE BEHAVIOR,"
                 "PRESSURE-OVERCLOSURE=LINEAR\n1.E6\n"
                 "*CONTACT PAIR,INTERACTION=SI,TYPE=NODE TO SURFACE\n")
        text += "".join(p + "\n" for p in pairs)
        rows = [[float(x) for x in line.split(",")]
                for line in "".join(b[0] for b in blocks).splitlines()]
        low, high = min(r[3] for r in rows), max(r[3] for r in rows)
        for name, z in (("BOTTOM", low), ("TOP", high)):
            text += f"*NSET,NSET={name}\n" + "".join(
                f"{int(r[0])}\n" for r in rows if r[3] == z)
        text += ("*BOUNDARY\nBOTTOM,1,3\nNALL,1,2\n*STEP\n*STATIC\n1.,1.\n"
                 "*BOUNDARY\nTOP,3,3,-0.01\n"
                 "*NODE PRINT,NSET=TOP,TOTALS=ONLY\nRF\n*END STEP\n")
        total = execute(ccx, text).split()[-3:]
        for value in total[:2]:
            assert abs(float(value)) < 1e-9, f"lateral force {total}"
        return float(total[2]) / width ** 2

    def faces(name):
        return [f"{name},S{i}" for i in range(1, 7)]

    two = [block(1, 1., 1, 0., 1.), block(101, 1., 1, 1., 2.)]
    # 0.01 / (1/1000 + 1/1000), less the small penetration
    for name, slave in (("one face", ["B,S1"]), ("all faces", faces("B")),
                        ("repeated", ["B,S1"] * 4),
                        ("all faces repeated", faces("B") * 4),
                        ("all nodes", [str(n) for n in range(101, 109)])):
        close(force(two, {"SL": slave, "MA": ["A,S2"]}, ["SL,MA"], 1.),
              -5., 2e-3, name)
    three = [block(1, 1.2, 2, 0., .5), block(101, 1.2, 3, .5, 1.),
             block(201, 1.2, 2, 1., 1.5)]
    nodes = [str(n) for n in range(101, 133)]
    for name, slave in (("two pairs", faces("B")), ("two nodal pairs", nodes)):
        # 0.01 / (1.5/1000), less the penetration of two interfaces
        close(force(three, {"SL": slave, "LO": ["A,S2"], "UP": ["C,S1"]},
                    ["SL,UP", "SL,LO"], 1.2), -6.66667, 2e-2, name)


TESTS = (materials_in_linear_steps, state_after_linear_steps,
         modal_dynamic_with_mpcs, large_slave_surfaces)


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
