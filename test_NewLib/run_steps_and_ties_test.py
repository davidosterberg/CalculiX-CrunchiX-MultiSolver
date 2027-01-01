#!/usr/bin/env python3
"""Regression tests for upstream defects in multi-step decks and ties.

Issue numbers refer to https://github.com/Dhondtguido/CalculiX/issues. All
decks ran without a message, but gave wrong results.
"""
import argparse
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from run_silent_results_test import CUBE, close, execute, parse, run


def nlgeom_after_linear_step(ccx):
    """#309: NLGEOM stays active after a linear procedure."""
    cube = CUBE.format(material="*ELASTIC\n1000.,0.\n*DENSITY\n1.")
    pull = "*CLOAD\nXMAX,1,25.\n"
    first = "*STEP,NLGEOM\n*STATIC\n1.,1.,1.e-5,1.\n*END STEP\n"
    last = "*STEP{}\n*STATIC\n1.,1.,1.e-5,1.\n" + pull + (
        "*NODE PRINT,NSET=XMAX\nU\n*END STEP\n")
    frequency = "*STEP\n*FREQUENCY\n2\n*END STEP\n"
    perturbation = frequency.replace("*STEP\n", "*STEP,PERTURBATION\n", 1)
    buckle = "*STEP\n*BUCKLE\n1\n*CLOAD\nXMAX,1,-1.\n*END STEP\n"
    # lambda (lambda^2 - 1) / 2 * E = 100
    nonlinear, linear = .08803396, .1
    for name, steps, expected in (
            ("static only", first + last.format(""), nonlinear),
            ("frequency", first + frequency + last.format(""), nonlinear),
            ("perturbation", first + perturbation + last.format(""), nonlinear),
            ("buckle", first + buckle + last.format(""), nonlinear),
            ("two linear steps", first + frequency + buckle + last.format(""),
             nonlinear),
            ("NLGEOM=NO", first + frequency + last.format(",NLGEOM=NO"), linear),
            ("NLGEOM=NO before", first + last.format(",NLGEOM=NO") + frequency
             + last.format(""), linear),
            ("never selected", frequency + last.format(""), linear)):
        dat = execute(ccx, cube + steps)
        last_step = parse(dat[dat.rindex(" displacements"):])[0][1]
        assert len(last_step) == 4, f"{name}: {last_step}"
        for values in last_step.values():
            close(values[0], expected, 1e-5, name)


def boundary_op_new(ccx):
    """#332: *BOUNDARY,OP=NEW keeps the equations and ties at the node."""
    top = ("*NODE\n11,0.,0.,1.\n12,1.,0.,1.\n13,1.,1.,1.\n14,0.,1.,1.\n"
           "15,0.,0.,2.\n16,1.,0.,2.\n17,1.,1.,2.\n18,0.,1.,2.\n"
           "*ELEMENT,TYPE=C3D8,ELSET=E\n2,11,12,13,14,15,16,17,18\n")
    upper_tie = ("*SURFACE,NAME=MS\n1,S2\n*SURFACE,NAME=SS\n2,S1\n"
           "*TIE,NAME=T,POSITION TOLERANCE=0.01\nSS,MS\n")
    geometry = CUBE[:CUBE.index("*NSET")]
    property_cards = ("*MATERIAL,NAME=M\n*ELASTIC\n1000.,0.3\n"
                      "*SOLID SECTION,ELSET=E,MATERIAL=M\n")
    axes = ("*NSET,NSET=N7\n7\n*NSET,NSET=N6\n6\n"
            "*TRANSFORM,NSET=N7,TYPE=R\n1.,1.,0.5,-1.,1.,1.\n"
            "*TRANSFORM,NSET=N6,TYPE=R\n1.,0.3,0.2,-0.4,1.,0.6\n")
    base = "1,1,3\n2,1,3\n3,1,3\n4,1,3\n"

    def equation(*terms):
        return f"*EQUATION\n{len(terms)}\n" + ",".join(
            f"{n},{d},{c}" for n, d, c in terms) + "\n"

    def solve(constraints, released, kept="", model="", extra="", load=""):
        first = f"*BOUNDARY\n{released}" if released else ""
        again = f"*BOUNDARY\n{kept}" if kept else ""
        deck = (geometry + extra + property_cards + axes + constraints
                + f"*BOUNDARY\n{base}{model}"
                + f"*STEP\n*STATIC\n{first}*CLOAD\n5,1,10.\n6,1,10.\n7,3,-20.\n"
                "*END STEP\n"
                f"*STEP\n*STATIC\n*BOUNDARY,OP=NEW\n{base}{again}"
                f"*CLOAD,OP=NEW\n5,2,30.\n6,2,30.\n8,2,30.\n{load}"
                "*NODE PRINT,NSET=NALL,GLOBAL=YES\nU\n*END STEP\n")
        return run(ccx, deck)[-1][1]

    seven = equation((7, 1, 1.), (6, 1, -1.))
    six = equation((6, 1, 1.), (7, 1, -1.))
    chain = six + equation((8, 2, 1.), (6, 1, -.5), (7, 3, .7))
    cases = [(f"{name}, released {released.split()}", constraints, released, {})
             for name, constraints in (("7 dependent", seven), ("6 dependent", six),
                                       ("two equations", chain))
             for released in ("7,2,2,0.01\n", "7,2,3,0.01\n",
                              "7,2,2,0.01\n6,2,3,0.02\n")]
    cases += [
        ("all directions", equation((8, 2, 1.), (7, 1, -1.), (7, 2, .5)),
         "7,1,3,0.01\n", {}),
        ("released and applied again", six, "7,2,2,0.01\n",
         {"kept": "7,2,2,0.03\n"}),
        ("another direction applied", seven, "7,2,2,0.01\n",
         {"kept": "7,3,3,0.03\n"}),
        ("tie", upper_tie, "7,2,2,0.01\n",
         {"extra": top, "load": "17,2,5.\n"})]
    for name, constraints, released, options in cases:
        # a linear step does not depend on the boundary conditions before it
        expected = solve(constraints, "", **options)
        for what, actual in (
                ("in step 1", solve(constraints, released, **options)),
                ("in the model", solve(constraints, "", model=released, **options))):
            for n in expected:
                for a, b in zip(actual[n], expected[n]):
                    assert abs(a - b) < 1e-6, (
                        f"{name} {what}, node {n}: {actual[n]}, {expected[n]}")


def coordinates(frd):
    """Return the nodal coordinates, after the adjustment of ties."""
    nodes = {}
    for line in frd[frd.index("    2C"):].splitlines()[1:]:
        if not line.startswith(" -1"):
            break
        nodes[int(line[3:13])] = [float(line[k:k + 12]) for k in (13, 25, 37)]
    return nodes


def block(first, element, low, high, kind="C3D8"):
    """Return a brick whose nodes are numbered from first on."""
    (a, b, c), (d, e, f) = low, high
    corners = [(x, y, z) for z in (c, f) for x, y in ((a, b), (d, b), (d, e), (a, e))]
    numbers = range(first, first + 8)
    return ("*NODE,NSET=NALL\n" + "".join(
        f"{n},{x},{y},{z}\n" for n, (x, y, z) in zip(numbers, corners))
        + f"*ELEMENT,TYPE={kind},ELSET=E\n{element}," + ",".join(map(str, numbers))
        + "\n")


def tie(name, nodes, faces, tolerance=None):
    return (f"*NSET,NSET=N{name}\n" + "".join(f"{n}\n" for n in nodes)
            + f"*SURFACE,NAME=S{name},TYPE=NODE\nN{name}\n*SURFACE,NAME=M{name}\n"
            + "".join(f"{face}\n" for face in faces) + f"*TIE,NAME={name}"
            + (f",POSITION TOLERANCE={tolerance}" if tolerance else "")
            + f"\nS{name},M{name}\n")


PROPERTIES = ("*MATERIAL,NAME=M\n*ELASTIC\n1000.,0.3\n"
              "*SOLID SECTION,ELSET=E,MATERIAL=M\n")


def tied_position(ccx, parts, fixed):
    """Return the coordinates after the adjustment; all parts are held."""
    return coordinates(execute(
        ccx, parts + PROPERTIES + "*BOUNDARY\n"
        + "".join(f"{n},1,3\n" for n in fixed)
        + "*STEP\n*STATIC\n*NODE FILE\nU\n*END STEP\n", "frd"))


def tie_beyond_edge(ccx):
    """#360: nodes far beyond a convex edge of the master surface."""
    cube = block(1, 1, (0., 0., 0.), (1., 1., 1.))
    for over, tied in ((1., False), (.2, False), (.03, True)):
        plate = block(11, 2, (.25, 0., 1.03), (1. + over, 1., 1.5))
        nodes = tied_position(
            ccx, cube + plate + tie("T", (11, 12, 13, 14),
                                    [f"1,S{i}" for i in range(1, 7)], .05),
            (1, 2, 3, 4, 15, 16, 17, 18))
        for n in (11, 14):
            close(nodes[n][2], 1., 1e-5, f"node {n} above the cube")
        for n in (12, 13):
            close(nodes[n][0], 1. if tied else 1. + over, 1e-5,
                  f"node {n}, {over} beyond the edge")

    # A curved surface: nodes above an edge between two faces stay tied.
    number, angle = 8, math.pi / 16
    deck = "*NODE,NSET=NALL\n"
    for i in range(number + 1):
        for j, (r, z) in enumerate(((1., 0.), (2., 0.), (2., 1.), (1., 1.))):
            deck += (f"{4 * i + j + 1},{r * math.cos(i * angle):.9f},"
                     f"{r * math.sin(i * angle):.9f},{z}\n")
    deck += "*ELEMENT,TYPE=C3D8,ELSET=E\n" + "".join(
        f"{i + 1}," + ",".join(str(4 * (i + k) + j) for k in (0, 1)
                               for j in (4, 3, 2, 1)) + "\n" for i in range(number))
    slaves = range(101, 101 + 9 * (number - 1))
    deck += "*NODE,NSET=NALL\n"
    for n in slaves:
        i, k = divmod(n - 101, 9)
        a = angle * (i + 1 + (k - 4) / 40)
        deck += (f"{n},{2.1 * math.cos(a):.9f},{2.1 * math.sin(a):.9f},"
                 f"{.3 + .05 * k:.2f}\n")
    deck += "*ELEMENT,TYPE=MASS,ELSET=EMASS\n" + "".join(
        f"{n},{n}\n" for n in slaves) + "*MASS,ELSET=EMASS\n1.\n"
    deck += tie("T", slaves, [f"{i + 1},S4" for i in range(number)], .15)
    deck += PROPERTIES + "*BOUNDARY\n" + "".join(
        f"{n},1,3,1.\n" for n in range(1, 4 * number + 5))
    moved = run(ccx, deck + "*STEP\n*STATIC\n*NODE PRINT,NSET=NT\nU\n*END STEP\n")
    assert len(moved[0][1]) == len(slaves)
    for n, values in moved[0][1].items():
        for value in values:
            close(value, 1., 1e-5, f"curved surface, node {n}")


def independent_ties(ccx):
    """#361: a tie does not depend on other ties."""
    cube = block(1, 1, (0., 0., 0.), (1., 1., 1.))
    held = [1, 2, 3, 4, 15, 16, 17, 18]

    # The second tie is on a neighboring face.
    first = cube + block(11, 2, (.5, 0., 1.), (1.04, 1., 1.5)) + tie(
        "T1", (11, 12, 13, 14), ("1,S2",), .05)
    second = block(21, 3, (1., 0., 0.), (1.5, 1., .8)) + tie(
        "T2", (21, 24, 25, 28), ("1,S4",), .05)
    for name, parts, more in (("alone", first, []),
                              ("neighbor", first + second, [22, 23, 26, 27])):
        nodes = tied_position(ccx, parts, held + more)
        for n in (12, 13):
            close(nodes[n][0], 1.04, 1e-5, f"{name}, node {n}")

    # The second tie connects much larger elements.
    first = cube + block(11, 2, (0., 0., 1.1), (1., 1., 1.6)) + tie(
        "T1", (11, 12, 13, 14), ("1,S2",))
    second = (block(21, 3, (1000., 0., 0.), (1100., 100., 100.))
              + block(31, 4, (1000., 0., 100.5), (1100., 100., 200.))
              + tie("T2", (31, 32, 33, 34), ("3,S2",)))
    nodes = tied_position(ccx, first + second,
                          held + [21, 22, 23, 24, 35, 36, 37, 38])
    for n in (11, 12, 13, 14):
        close(nodes[n][2], 1.1, 1e-5, f"default tolerance, node {n}")
    for n in (31, 32, 33, 34):
        close(nodes[n][2], 100., 1e-5, f"default tolerance, node {n}")

    # Three ties use the same master surface of two elements.
    parts = ("*NODE,NSET=NALL\n1,0.,0.,0.\n2,1.,0.,0.\n3,2.,0.,0.\n4,0.,1.,0.\n"
             "5,1.,1.,0.\n6,2.,1.,0.\n7,0.,0.,1.\n8,1.,0.,1.\n9,2.,0.,1.\n"
             "10,0.,1.,1.\n11,1.,1.,1.\n12,2.,1.,1.\n*ELEMENT,TYPE=C3D8,ELSET=E\n"
             "1,1,2,5,4,7,8,11,10\n2,2,3,6,5,8,9,12,11\n")
    fixed, slaves = list(range(1, 13)), []
    for i in range(3):
        n = 20 * (i + 1)
        parts += block(n, 3 + i, (.1, .1 + .3 * i, 1.02), (1.9, .3 + .3 * i, 1.5))
        parts += tie(f"T{i}", range(n, n + 4), ("1,S2", "2,S2"), .05)
        slaves += range(n, n + 4)
        fixed += range(n + 4, n + 8)
    nodes = tied_position(ccx, parts, fixed)
    for n in slaves:
        close(nodes[n][2], 1., 1e-5, f"shared master surface, node {n}")


TESTS = (nlgeom_after_linear_step, boundary_op_new, tie_beyond_edge,
         independent_ties)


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
