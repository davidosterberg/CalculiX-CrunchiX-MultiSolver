#!/usr/bin/env python3
"""Check upstream bugs which gave wrong results without a message.

The numbers are the issues at https://github.com/Dhondtguido/CalculiX/issues,
on whose input decks the small models below are based. The expected values are
exact solutions, or come from an equivalent model without the critical feature.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

CUBE = """*NODE,NSET=NALL
1,0.,0.,0.
2,1.,0.,0.
3,1.,1.,0.
4,0.,1.,0.
5,0.,0.,1.
6,1.,0.,1.
7,1.,1.,1.
8,0.,1.,1.
*ELEMENT,TYPE=C3D8,ELSET=E
1,1,2,3,4,5,6,7,8
*NSET,NSET=XMAX
2,3,6,7
*MATERIAL,NAME=M
{material}
*SOLID SECTION,ELSET=E,MATERIAL=M
*BOUNDARY
1,1,3
4,1,1
4,3,3
5,1,2
8,1,1
"""


def execute(ccx, deck, output="dat"):
    """Return the .dat file, or the one with the given extension or ending."""
    with tempfile.TemporaryDirectory(prefix="ccx_silent_") as folder:
        Path(folder, "job.inp").write_text(deck)
        result = subprocess.run([str(ccx), "job"], cwd=folder, text=True,
                                capture_output=True, timeout=60,
                                # fill allocated memory: no zeros by chance
                                env=dict(os.environ, OMP_NUM_THREADS="1",
                                         MALLOC_PERTURB_="85"))
        assert result.returncode == 0, result.stdout[-600:] + result.stderr
        name = f"job{output}" if output.startswith("_") else f"job.{output}"
        return Path(folder, name).read_text()


def parse(dat):
    """Return a list of (title, {number: values}) blocks."""
    blocks = []
    for line in dat.splitlines():
        row = line.split()
        if re.search("[A-DF-Za-z]", line):
            blocks.append((line.strip(), {}))
        elif row:
            if len(row) == 3 and "total force" in blocks[-1][0]:
                row.insert(0, "0")
            # the first line of every node or element
            blocks[-1][1].setdefault(int(row[0]), [float(x) for x in row[1:]])
    return [b for b in blocks if b[1]]


def run(ccx, deck):
    return parse(execute(ccx, deck))


def eigenvalues(dat):
    """Return the different eigenvalues, lowest first; a mode can occur twice."""
    number = r"\s+-?\d\.\d+E[+-]\d+"
    # [nodal diameter,] mode number, eigenvalue, three frequencies
    values = sorted(float(v) for v in re.findall(
        rf"^(?:\s+\d+)+({number}){number * 3}\s*$", dat, re.M))
    return [b for a, b in zip([0.] + values, values) if b > 1.001 * a]


def close(actual, expected, tolerance, what):
    assert math.isclose(actual, expected, rel_tol=tolerance,
                        abs_tol=1e-9), f"{what}: {actual}, expected {expected}"


def kinematic_hardening(ccx):
    """#315: back stress of the geometrically linear plasticity routine."""
    for hardening in ("KINEMATIC", "COMBINED", "ISOTROPIC"):
        # yield stress 1, slope 1: S11 = 1 + plastic strain
        blocks = run(ccx, CUBE.format(
            material=f"*ELASTIC\n1000.,0.\n*PLASTIC,HARDENING={hardening}\n"
                     "1.,0.\n2.,1.") + """*STEP,INC=1000
*STATIC,DIRECT
0.1,1.
*BOUNDARY
XMAX,1,1,0.1
*EL PRINT,ELSET=E
S
*END STEP
""")
        assert len(blocks) == 10
        for i, (_, values) in enumerate(blocks, 1):
            strain = 0.01 * i
            close(values[1][1], (1. + strain) / 1.001, 1e-5, hardening)

    # Reversal: the elastic range stays 2, its centre has moved.
    blocks = run(ccx, CUBE.format(
        material="*ELASTIC\n1000.,0.\n*PLASTIC,HARDENING=KINEMATIC\n"
                 "1.,0.\n2.,1.") + "".join(f"""*STEP,INC=1000
*STATIC,DIRECT
0.1,1.
*BOUNDARY
XMAX,1,1,{u}
*EL PRINT,ELSET=E
S
*END STEP
""" for u in (0.05, 0.)))
    # S11 = -1 + plastic strain = -1 - S11/E
    close(blocks[-1][1][1][1], -1. / 1.001, 1e-5, "reversal")


def norton_units(ccx):
    """#314: a small Norton constant must not be replaced by 1.e-20."""
    for nlgeom in ("", ",NLGEOM"):
        # stress 1.e8 Pa, creep rate 1.e-22*(1.e8)**2 = 1.e-6 per s
        blocks = run(ccx, CUBE.format(
            material="*ELASTIC\n2.e11,0.\n*CREEP\n1.e-22,2.,0.")
            + f"""*STEP,INC=1000{nlgeom}
*VISCO,CETOL=1.e-3
0.01,1.,1.e-5,1.
*CLOAD
XMAX,1,2.5e7
*NODE PRINT,NSET=XMAX
U
*END STEP
""")
        close(blocks[-1][1][7][0], 5.01e-4, 1e-3, "creep" + nlgeom)


def prescribed_springs(ccx):
    """#313: spring forces due to a prescribed displacement, linear step."""
    blocks = run(ccx, """*NODE,NSET=NALL
1,0.,0.,0.
2,1.,0.,0.
*ELEMENT,TYPE=SPRING2,ELSET=S12
1,1,2
*ELEMENT,TYPE=SPRING1,ELSET=S2
2,2
*SPRING,ELSET=S12
1,1
100.
*SPRING,ELSET=S2
1
100.
*BOUNDARY
1,2,3
2,2,3
*STEP
*STATIC
*BOUNDARY
1,1,1,0.01
*NODE PRINT,NSET=NALL
U,RF
*END STEP
""")
    close(blocks[0][1][2][0], 0.005, 1e-5, "SPRING2 displacement")
    close(blocks[1][1][1][0], 0.5, 1e-5, "SPRING2 reaction")
    close(blocks[1][1][2][0], 0., 1e-5, "SPRING2 free node")

    # A dependent degree of freedom with a SPRING1: u2y = 0.5*u2x + u3x
    blocks = run(ccx, """*NODE,NSET=NALL
2,0.,0.,0.
3,1.,0.,0.
*ELEMENT,TYPE=SPRING1,ELSET=S1
1,2
*ELEMENT,TYPE=SPRING1,ELSET=S2
2,2
*SPRING,ELSET=S1
1
100.
*SPRING,ELSET=S2
2
200.
*EQUATION
3
2,2,1.,2,1,-0.5,3,1,-1.
*BOUNDARY
2,3,3
3,1,1,0.01
*STEP
*STATIC
*NODE PRINT,NSET=NALL
U
*END STEP
""")
    close(blocks[0][1][2][0], -0.02 / 3., 1e-5, "SPRING1 x")
    close(blocks[0][1][2][1], 0.02 / 3., 1e-5, "SPRING1 y")


def plane_mass(ccx):
    """#306: mass of plane and axisymmetric elements in implicit dynamics."""
    corners = "1,0.,0.\n2,2.,0.\n3,2.,1.\n4,0.,1.\n"
    middle = "5,1.,0.\n6,2.,.5\n7,1.,1.\n8,0.,.5\n"
    jobs = [(t, load) for t in ("CPE4", "CPS4", "CPE8R", "CPS8R", "CPE8")
            for load in ("force", "gravity")]
    jobs += [("CAX4", "gravity"), ("CAX8R", "gravity")]
    for kind, load in jobs:
        quadratic = "8" in kind
        nodes = corners + (middle if quadratic else "")
        ring = kind.startswith("CAX")
        if ring:
            nodes = re.sub(r"^(\d),(\d)\.", lambda m: f"{m[1]},{int(m[2]) + 1}.",
                           nodes, flags=re.M)
        free, held = (2, 1) if ring else (1, 2)
        if load == "force":  # total force 8, mass 4
            cards = "*CLOAD\n" + ("".join(
                f"{n},1,{-2 / 3 if n < 5 else 8 / 3}\n" for n in range(1, 9))
                if quadratic else "NALL,1,2.\n")
            expected = 1.
        else:
            cards = f"*DLOAD\nE,GRAV,1.,{2 - free},{free - 1},0.\n"
            expected = 0.5
        blocks = run(ccx, f"""*NODE,NSET=NALL
{nodes}*ELEMENT,TYPE={kind},ELSET=E
1,{"1,2,3,4,5,6,7,8" if quadratic else "1,2,3,4"}
*MATERIAL,NAME=M
*ELASTIC
1000.,0.3
*DENSITY
2.
*SOLID SECTION,ELSET=E,MATERIAL=M
1.
*BOUNDARY
NALL,{held},{held}
*STEP
*DYNAMIC,DIRECT
0.1,1.
{cards}*NODE PRINT,NSET=NALL
U
*END STEP
""")
        for values in blocks[-1][1].values():
            close(values[free - 1], expected, 1e-4, f"{kind} {load}")


def reduced_integration_mass(ccx):
    """#358: free fall of 4-node and 2-node elements with reduced integration."""
    sections = {"S4R": "SHELL SECTION", "M3D4R": "MEMBRANE SECTION",
                "B31R": "BEAM SECTION,SECTION=RECT"}
    for kind in ("CPE4R", "CPS4R", "CAX4R", "S4R", "M3D4R", "B31R"):
        plane = kind.startswith("C")
        beam = kind == "B31R"
        section = sections.get(kind, "SOLID SECTION")
        # plane elements fall in y, the others across their plane or axis
        gravity = "0.,1.,0." if plane else "0.,0.,1."
        blocks = run(ccx, f"""*NODE,NSET=NALL
1,1.,0.,0.
2,2.,0.,0.
3,2.,1.,0.
4,1.,1.,0.
*ELEMENT,TYPE={kind},ELSET=E
{"1,1,2" if beam else "1,1,2,3,4"}
*NSET,NSET=NE
{"1,2" if beam else "1,2,3,4"}
*MATERIAL,NAME=M
*ELASTIC
1000.,0.3
*DENSITY
2.
*{section},ELSET=E,MATERIAL=M
{"0.1,0.1" if beam else "0.1"}
*STEP
*DYNAMIC,DIRECT
0.1,1.
*DLOAD
E,GRAV,1.,{gravity}
*NODE PRINT,NSET=NE
U
*END STEP
""")
        assert len(blocks) == 10, f"{kind}: {len(blocks)} increments"
        u = {n: v[1 if plane else 2] for n, v in blocks[-1][1].items()}
        if kind == "CAX4R":
            # One point gives all nodes the same load, but the outer ones have
            # more mass (4:5): the ring deforms, its mean motion is exact.
            u = {"mean": (4 * (u[1] + u[4]) + 5 * (u[2] + u[3])) / 18}
        for n, value in u.items():
            close(value, 0.5, 1e-4, f"{kind} node {n}")


def mixed_orientation(ccx):
    """#368: nodal stress of elements without orientation with GLOBAL=NO."""
    # Uniaxial stress 1; only the second cube has an orientation, cos = 0.8.
    deck = """*NODE
9,2.,0.,0.
10,2.,1.,0.
11,2.,0.,1.
12,2.,1.,1.
*ELEMENT,TYPE={0},ELSET=E2
2,2,9,10,3,6,11,12,7
*ORIENTATION,NAME=O
0.8,0.6,0.,-0.6,0.8,0.
*SOLID SECTION,ELSET=E2,MATERIAL=M,ORIENTATION=O
*STEP
*STATIC
*BOUNDARY
9,1,1,0.002
10,1,1,0.002
11,1,1,0.002
12,1,1,0.002
*EL FILE,GLOBAL=NO
S
*END STEP
"""
    for kind in ("C3D8", "C3D8R", "C3D8I"):
        cube = CUBE.format(material="*ELASTIC\n1000.,0.3")
        frd = execute(ccx, cube.replace("C3D8", kind) + deck.format(kind), "frd")
        stress = frd[frd.index(" -4  STRESS"):]
        rows = {int(line[3:13]): [float(line[k:k + 12]) for k in (13, 25, 49)]
                for line in stress[:stress.index("\n -3")].splitlines()
                if line.startswith(" -1")}
        for nodes, share in (((1, 4, 5, 8), 0.), ((2, 3, 6, 7), .5),
                             ((9, 10, 11, 12), 1.)):
            for n in nodes:
                # SXX, SYY, SXY in the system of each element, averaged
                for value, turned, name in zip(rows[n], (.64, .36, -.48),
                                               ("SXX", "SYY", "SXY")):
                    first = 1. if name == "SXX" else 0.
                    expected = (1 - share) * first + share * turned
                    assert abs(value - expected) < 1e-4, (
                        f"{kind} node {n} {name}: {value}, expected {expected}")


EDGES = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
         (0, 4), (1, 5), (2, 6), (3, 7)]


def hexahedron(base, top):
    points = base + top
    return points + [tuple((points[a][i] + points[b][i]) / 2 for i in range(3))
                     for a, b in EDGES]


def square(low, high, z):
    return [(low, low, z), (high, low, z), (high, high, z), (low, high, z)]


def pyramid_model(ccx, step, turns=(0,), cyclic=False):
    """Run a block and a collapsed C3D20 on top, whose tip is tied to the block.

    The model is repeated for every quarter turn about the z-axis. If cyclic,
    a separate cube at the axis provides the faces of a sector.
    """
    parts = {"BLOCK": hexahedron(square(.5, 1.5, 3.), square(.5, 1.5, 4.)),
             # the mirrored order of the base makes the volume positive
             "PYRAMID": hexahedron(square(.4, 1.6, 6.)[::-1], [(1., 1., 4.)] * 4)}
    if cyclic:
        parts["CUBE"] = hexahedron(square(0., 2., 0.), square(0., 2., 2.))
    nodes, elements = {}, []
    for turn in turns:
        for name, points in parts.items():
            element = []
            for x, y, z in points:
                for _ in range(turn):
                    x, y = -y, x
                # the tip and the block are different nodes, the cubes are joined
                element.append(nodes.setdefault((name, x + 0., y + 0., z),
                                                len(nodes) + 1))
            elements.append((name, element))

    def lines(numbers, text=""):
        return "".join(f"{n}{text}\n" for n in numbers)

    def select(name, condition):
        return [n for (part, *xyz), n in nodes.items()
                if part == name and condition(*xyz)]

    deck = "*NODE,NSET=NALL\n" + "".join(
        f"{n},{x},{y},{z}\n" for (_, x, y, z), n in nodes.items())
    for i, (name, element) in enumerate(elements, 1):
        deck += (f"*ELEMENT,TYPE=C3D20,ELSET=E{name}\n{i},"
                 + ",".join(map(str, element[:15])) + ",\n"
                 + ",".join(map(str, element[15:])) + "\n")
    deck += ("*NSET,NSET=ENDS\n" + lines(select("BLOCK", lambda x, y, z: z == 3.)
                                         + select("PYRAMID", lambda x, y, z: z == 6.))
             + "*NSET,NSET=TIPS\n" + lines(select("PYRAMID", lambda x, y, z: z == 4.))
             + "*MATERIAL,NAME=M\n*ELASTIC\n1000.,0.3\n*DENSITY\n1.\n"
             + "".join(f"*SOLID SECTION,ELSET=E{name},MATERIAL=M\n" for name in parts)
             + """*SURFACE,NAME=SS,TYPE=NODE
TIPS
*SURFACE,NAME=SM
EBLOCK,S2
*TIE,NAME=T1,POSITION TOLERANCE=.5,ADJUST=NO
SS,SM
""")
    if cyclic:
        # Hold the cubes, except for the face which depends on the other one.
        sector = len(turns) == 1
        deck += "*BOUNDARY\n" + lines(select(
            "CUBE", lambda x, y, z: x != 0. or (y != 0. and not sector)), ",1,3")
        if sector:
            deck += ("*SURFACE,NAME=LEFT,TYPE=NODE\n"
                     + lines(select("CUBE", lambda x, y, z: x == 0.))
                     + "*SURFACE,NAME=RIGHT,TYPE=NODE\n"
                     + lines(select("CUBE", lambda x, y, z: y == 0.))
                     + "*TIE,CYCLIC SYMMETRY,NAME=T2,POSITION TOLERANCE=.01\n"
                     "LEFT,RIGHT\n*CYCLIC SYMMETRY MODEL,N=4,NGRAPH=1,TIE=T2\n"
                     "0.,0.,0.,0.,0.,1.\n")
    return execute(ccx, deck + step)


def collapsed_tied_element(ccx):
    """#381: a tied node which occurs several times in one element."""
    # A rigid translation needs no reaction (stiffness matrix).
    displacements, reaction = parse(pyramid_model(ccx, """*STEP
*STATIC
*BOUNDARY
ENDS,1,3,1.
*NODE PRINT,NSET=NALL
U
*NODE PRINT,NSET=ENDS,TOTALS=ONLY
RF
*END STEP
"""))
    for n, u in displacements[1].items():
        for value in u:
            close(value, 1., 1e-5, f"rigid translation, node {n}")
    for force in reaction[1][0]:
        assert abs(force) < 1e-6, f"reaction on a rigid translation: {force}"

    # A free fall (mass matrix).
    fall = parse(pyramid_model(ccx, """*STEP
*DYNAMIC,DIRECT
0.1,1.
*DLOAD
EBLOCK,GRAV,1.,0.,0.,-1.
EPYRAMID,GRAV,1.,0.,0.,-1.
*NODE PRINT,NSET=NALL
U
*END STEP
"""))
    for n, u in fall[-1][1].items():
        close(u[2], -0.5, 1e-4, f"free fall, node {n}")

    # A sector with cyclic symmetry has the frequencies of the whole.
    step = "*BOUNDARY\nENDS,1,3\n*STEP\n*FREQUENCY\n{}\n"
    single = eigenvalues(pyramid_model(ccx, step.format(6) + "*END STEP\n"))
    whole = eigenvalues(pyramid_model(ccx, step.format(16) + "*END STEP\n",
                                      range(4), cyclic=True))
    sector = eigenvalues(pyramid_model(
        ccx, step.format(6) + "*SELECT CYCLIC SYMMETRY MODES,NMIN=0,NMAX=0\n"
        "*END STEP\n", cyclic=True))
    assert min(map(len, (single, whole, sector))) >= 2, (single, whole, sector)
    for a, b, c in zip(single[:2], whole, sector):
        close(b, a, 1e-5, "eigenvalue of the whole")
        close(c, a, 1e-5, "eigenvalue of the sector")


def block_mesh(first_node, first_element, x, z):
    n, m = len(x), len(z)
    nodes = [(first_node + i + n * (j + n * k), x[i], x[j], z[k])
             for k in range(m) for j in range(n) for i in range(n)]
    elements = []
    for k in range(m - 1):
        for j in range(n - 1):
            for i in range(n - 1):
                a = first_node + i + n * (j + n * k)
                low = [a, a + 1, a + n + 1, a + n]
                elements.append((first_element + len(elements),
                                 *low, *(b + n * n for b in low)))
    return nodes, elements


def ring_model(ccx, across, connection, diameter=None):
    """Run a ring, or a quarter of it if a nodal diameter is given.

    A small block on every quarter is connected to the ring: by a tie, or by
    equations in the given order.
    """
    nodes, ring, blocks = {}, [], []
    connect = ""
    radii = (1., 1.6, 2.2)

    def node(part, x, y, z, turn):
        for _ in range(turn):
            x, y = -y, x
        return nodes.setdefault((part, round(x, 9) + 0., round(y, 9) + 0., z),
                                len(nodes) + 1)

    def lines(numbers):
        return "".join(f"{n}\n" for n in numbers)

    for turn in range(4 if diameter is None else 1):
        def corner(i, k):
            angle = math.pi / 2 * k / across
            return radii[i] * math.cos(angle), radii[i] * math.sin(angle)

        for k in range(across):
            for i in (0, 1):
                face = [corner(i, k), corner(i + 1, k), corner(i + 1, k + 1),
                        corner(i, k + 1)]
                ring.append([node("R", *p, z, turn) for z in (0., 1.) for p in face])
        # the last face of the loop: the outer element at the upper sector face
        bottom = [tuple((1 - a) * ((1 - b) * face[0][i] + b * face[3][i])
                        + a * ((1 - b) * face[1][i] + b * face[2][i]) for i in (0, 1))
                  for a, b in ((.25, .3), (.8, .3), (.8, .75), (.25, .75))]
        block = [node("B", *p, z, turn) for z in (1., 2.5) for p in bottom]
        blocks.append(block)
        edge = node("R", *corner(2, across), 1., turn)
        for d in (1, 2, 3):
            first = f"*EQUATION\n2\n{block[0]},{d},1.,{edge},{d},-1.\n"
            others = "".join(f"*EQUATION\n2\n{n},{d},1.,{block[0]},{d},-1.\n"
                             for n in block[1:4])
            connect += first + others if connection == "forward" else others + first
    if connection == "tie":
        connect = ("*SURFACE,NAME=SS,TYPE=NODE\n"
                   + lines(n for b in blocks for n in b[:4])
                   + "*SURFACE,NAME=SM\nRING,S2\n"
                   "*TIE,NAME=T1,POSITION TOLERANCE=.1,ADJUST=NO\nSS,SM\n")
    left = [] if diameter is None else [
        n for (part, x, _, _), n in nodes.items() if part == "R" and x == 0.]
    right = [n for (part, _, y, _), n in nodes.items() if part == "R" and y == 0.]
    deck = "*NODE\n" + "".join(f"{n},{x!r},{y!r},{z}\n"
                               for (_, x, y, z), n in nodes.items())
    for i, element in enumerate(ring + blocks, 1):
        part = "RING" if i <= len(ring) else "BLOCK"
        deck += (f"*ELEMENT,TYPE=C3D8,ELSET={part}\n{i},"
                 + ",".join(map(str, element)) + "\n")
    deck += ("*MATERIAL,NAME=M\n*ELASTIC\n1000.,0.3\n*DENSITY\n1.\n"
             "*SOLID SECTION,ELSET=RING,MATERIAL=M\n"
             "*SOLID SECTION,ELSET=BLOCK,MATERIAL=M\n" + connect)
    if diameter is not None:
        deck += ("*SURFACE,NAME=LEFT,TYPE=NODE\n" + lines(left)
                 + "*SURFACE,NAME=RIGHT,TYPE=NODE\n" + lines(right)
                 + "*TIE,CYCLIC SYMMETRY,NAME=T2,POSITION TOLERANCE=.01\nLEFT,RIGHT\n"
                 "*CYCLIC SYMMETRY MODEL,N=4,NGRAPH=1,TIE=T2\n0.,0.,0.,0.,0.,1.\n")
    deck += "*BOUNDARY\n" + "".join(
        f"{n},1,3\n" for (part, x, y, _), n in nodes.items()
        if part == "R" and math.hypot(x, y) < 1.01 and n not in left)
    deck += f"*STEP\n*FREQUENCY\n{30 if diameter is None else 6}\n"
    if diameter is not None:
        deck += f"*SELECT CYCLIC SYMMETRY MODES,NMIN={diameter},NMAX={diameter}\n"
    return eigenvalues(execute(ccx, deck + "*END STEP\n"))


def cyclic_symmetry_mpcs(ccx):
    """Cyclic symmetry: MPCs using nodes on the dependent sector face."""
    for across, connection in ((2, "tie"), (1, "tie"),
                               (2, "forward"), (2, "backward")):
        whole = ring_model(ccx, across, connection)
        for diameter in (0, 1, 2):
            what = f"{connection}, {across} elements, nodal diameter {diameter}"
            if across == 1 and diameter > 0:
                # the master face connects both sector faces: not supported
                try:
                    ring_model(ccx, across, connection, diameter)
                except AssertionError as error:
                    assert "is not supported" in str(error), f"{what}: {error}"
                    continue
                raise AssertionError(f"{what}: must stop with an error")
            for value in ring_model(ccx, across, connection, diameter)[:3]:
                nearest = min(whole, key=lambda x: abs(x - value))
                close(value, nearest, 1e-5, what)


def contact_with_knot(ccx):
    """#392: surface contact, shell knots depending on *EQUATION."""
    lower = block_mesh(1, 1, [-2. + 2.8 * i for i in range(6)], [-5., -2.5, 0.])
    upper = block_mesh(109, 51, [2.5 * i for i in range(5)], [0., 2.5, 5.])
    shell_nodes, shells = [], []
    for j in range(5):
        y = 2.5 * j
        shell_nodes += [(184 + 3 * j, 10., y, 5.), (185 + 3 * j, 14., y, 5.),
                        (186 + 3 * j, 10., y, 9.)]
    for side in (1, 2):
        for j in range(4):
            a = 184 + 3 * j
            shells.append((83 + len(shells), a, a + side, a + side + 3, a + 3))

    def table(rows):
        return "".join(",".join(map(str, row)) + "\n" for row in rows)

    pairs = [(184 + 3 * j, 163 + 5 * j) for j in range(5)]
    deck = ("*NODE,NSET=NALL\n" + table(lower[0] + upper[0] + shell_nodes)
            + "*ELEMENT,TYPE=C3D8,ELSET=EB\n" + table(lower[1] + upper[1])
            + "*ELEMENT,TYPE=S4,ELSET=ES\n" + table(shells)
            + "*SURFACE,NAME=M\n" + table((i, "S2") for i in range(26, 51))
            + "*SURFACE,NAME=S\n" + table((i, "S1") for i in range(51, 67))
            + """*MATERIAL,NAME=ST
*ELASTIC
210000.,.3
*SOLID SECTION,ELSET=EB,MATERIAL=ST
*SHELL SECTION,ELSET=ES,MATERIAL=ST
1.
*SURFACE INTERACTION,NAME=I
*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR
1.e6
*FRICTION
.3,1.e5
*CONTACT PAIR,INTERACTION=I,TYPE=SURFACE TO SURFACE
S,M
*BOUNDARY
""" + table((n, 1, 3) for n in range(1, 37))
            + table((a, 4, 6) for a, _ in pairs))
    step = ("*STEP,INC=100\n*STATIC\n.3,1.\n*CLOAD\n"
            + table((n, 3, -200.) for n in range(159, 184))
            + "".join(f"{185 + 3 * j},3,-20.\n{186 + 3 * j},1,10.\n"
                      for j in range(5))
            + "*NODE PRINT,NSET=NALL\nU\n*END STEP\n")
    equations = "".join(f"*EQUATION\n2\n{a},{d},1.,{b},{d},-1.\n"
                        for a, b in pairs for d in (1, 2, 3))
    springs = ""
    for d in (1, 2, 3):
        springs += (f"*ELEMENT,TYPE=SPRING2,ELSET=K{d}\n"
                    + table((100 * d + j, a, b) for j, (a, b) in enumerate(pairs))
                    + f"*SPRING,ELSET=K{d}\n{d},{d}\n1.e9\n")
    actual = run(ccx, deck + equations + step)[-1][1]
    expected = run(ccx, deck + springs + step)[-1][1]
    largest = max(abs(x) for n in range(159, 199) for x in expected[n])
    for n in range(159, 199):
        for a, b in zip(actual[n], expected[n]):
            assert abs(a - b) < 2e-3 * largest, (n, actual[n], expected[n])


COLUMN = """*NODE,NSET=NALL
1,0.,0.,0.
2,0.2,0.,0.
3,0.2,0.2,0.
4,0.,0.2,0.
5,0.,0.,1.
6,0.2,0.,1.
7,0.2,0.2,1.
8,0.,0.2,1.
*ELEMENT,TYPE=C3D8I,ELSET=E
1,1,2,3,4,5,6,7,8
*NSET,NSET=TOP
5,6,7,8
*MATERIAL,NAME=M
*ELASTIC
1000.,0.3
*DENSITY
1.
*SOLID SECTION,ELSET=E,MATERIAL=M
*BOUNDARY
1,1,3
2,1,3
3,1,3
4,1,3
"""


def perturbation_reference(ccx):
    """#283: a perturbation step refers to the last static step."""
    def step(procedure, load="", parameter="", output=""):
        return (f"*STEP{parameter}\n*{procedure}\n"
                + (f"*CLOAD\nTOP,{load}\n" if load else "") + output + "*END STEP\n")

    lateral = step("BUCKLE\n2", "1,0.1", ",PERTURBATION")
    plain = step("BUCKLE\n2", "1,0.1")
    # the output at the integration points stores the stresses, too
    modal = (step("FREQUENCY,STORAGE=YES\n4", "1,0.")
             + step("MODAL DYNAMIC\n0.1,1.", "1,0.1",
                    output="*EL PRINT,ELSET=E\nS,ENER\n"))
    frequency = step("FREQUENCY\n2", parameter=",PERTURBATION")
    buckle = step("BUCKLE\n2", "3,-0.1", ",PERTURBATION")
    fixed = step("STATIC", output="*BOUNDARY,FIXED\nTOP,1,3\n"
                                  "*NODE PRINT,NSET=TOP\nU\n")

    def last_step(steps):
        dat = execute(ccx, COLUMN + steps)
        if steps.endswith(fixed):
            return [x for v in parse(dat)[-1][1].values() for x in v]
        if steps.endswith(buckle):
            table = dat[dat.rindex("B U C K L I N G"):]
            return [float(x) for x in re.findall(r"^ +\d+ +(\S+)$", table, re.M)]
        return eigenvalues(dat[dat.rindex("E I G E N V A L U E   O U T P U T"):])

    for preload, parameter in (("", ""), ("3,-0.05", ""), ("3,-0.05", ",NLGEOM")):
        static = step("STATIC", preload, parameter)
        for last in (frequency, buckle, fixed):
            expected = last_step(static + last)
            assert expected, last
            for name, between in (("perturbation buckle", lateral),
                                  ("buckle", plain), ("modal", modal),
                                  ("two modal", modal + modal),
                                  ("modal and frequency", modal + frequency)):
                # the displacements of a modal dynamic step can be frozen
                if (last == fixed) and ("modal" in name):
                    continue
                actual = last_step(static + between + last)
                assert len(actual) == len(expected), (name, last, actual)
                for a, b in zip(actual, expected):
                    assert abs(a - b) <= 1e-5 * max(map(abs, expected)), (
                        f"{name}, preload {preload + parameter}, {last.split()[1]}:"
                        f" {actual}, expected {expected}")
    free, loaded = (last_step(step("STATIC", x) + frequency)[0]
                    for x in ("", "3,-0.05"))
    assert loaded < 0.9 * free


def nonlinear_springs(ccx):
    """#335: nonlinear springs and materials in steps without NLGEOM."""
    table = "0.,0.\n50.,0.5\n100.,1.5\n"
    kinds = (("SPRING2", "1,1,2", "1,1\n"), ("SPRING1", "1,1", "1\n"),
             ("SPRINGA", "1,1,2", ""))
    for kind, nodes, dofs in kinds:
        model = (f"*NODE,NSET=NALL\n1,1.,0.,0.\n2,0.,0.,0.\n"
                 f"*ELEMENT,TYPE={kind},ELSET=K\n{nodes}\n"
                 f"*SPRING,ELSET=K,NONLINEAR\n{dofs}{table}"
                 # another degree of freedom, since one is not enough for ARPACK
                 "*NODE,NSET=NALL\n3,5.,0.,0.\n*ELEMENT,TYPE=SPRING1,ELSET=L\n3,3\n"
                 "*SPRING,ELSET=L\n2\n1.e4\n*BOUNDARY\n3,1\n3,3\n"
                 "*ELEMENT,TYPE=MASS,ELSET=P\n4,1\n5,3\n*MASS,ELSET=P\n1.\n"
                 "*BOUNDARY\n1,2,3\n2,1,3\n")
        pull = ("*CLOAD\n1,1,60.\n*NODE PRINT,NSET=NALL\nU,RF\n*END STEP\n")
        frequency = "*STEP\n*FREQUENCY\n1\n*END STEP\n"
        for name, steps in (
                ("static", "*STEP\n*STATIC\n" + pull),
                ("increments", "*STEP\n*STATIC,DIRECT\n0.1,1.\n" + pull),
                ("NLGEOM=NO", "*STEP,NLGEOM=NO\n*STATIC\n" + pull),
                ("after frequency", frequency + "*STEP\n*STATIC\n" + pull)):
            dat = execute(ccx, model + steps)
            blocks = parse(dat[dat.rindex(" displacements"):])
            close(blocks[0][1][1][0], 0.7, 1e-5, f"{kind}, {name}")
            if kind != "SPRING1":
                close(blocks[1][1][2][0], -60., 1e-5, f"{kind}, {name}, reaction")

        # A modal dynamic step is still linear, with the first slope.
        modal = ("*STEP\n*MODAL DYNAMIC\n0.01,0.1\n*CLOAD\n1,1,10.\n"
                 "*NODE PRINT,NSET=NALL\nU\n*END STEP\n")
        store = frequency.replace("FREQUENCY", "FREQUENCY,STORAGE=YES").replace(
            "*END", "*CLOAD\n1,1,0.\n*END")
        dat = execute(ccx, model + store + modal)
        value = parse(dat[dat.rindex(" displacements"):])[0][1][1][0]
        close(value, 0.1 * (1. - math.cos(1.)), 1e-4, f"{kind}, modal dynamic")

    # Plasticity: a static step after a linear procedure.
    plastic = CUBE.format(material="*ELASTIC\n1000.,0.\n*DENSITY\n1.\n"
                                   "*PLASTIC\n50.,0.\n150.,1.")
    pull = ("*STEP\n*STATIC\n*CLOAD\nXMAX,1,20.\n*NODE PRINT,NSET=XMAX\nU\n"
            "*END STEP\n")
    dat = execute(ccx, plastic + "*STEP\n*FREQUENCY\n1\n*END STEP\n" + pull)
    values = parse(dat[dat.rindex(" displacements"):])[0][1]
    assert len(values) == 4
    for value in values.values():
        close(value[0], 80. / 1000. + 30. / 100., 1e-4, "plastic")


def undeformed_sections(ccx):
    """#362: section forces and moments in linear steps after the first."""
    beam = ("*NODE,NSET=NALL\n1,0.,0.,0.\n2,0.5,0.,0.\n3,1.,0.,0.\n4,1.5,0.,0.\n"
            "5,2.,0.,0.\n*ELEMENT,TYPE=B32R,ELSET=E\n1,1,2,3\n2,3,4,5\n"
            "*MATERIAL,NAME=M\n*ELASTIC\n{}\n"
            "*BEAM SECTION,ELSET=E,MATERIAL=M,SECTION={}\n0.1,0.1\n0.,0.,1.\n"
            "*BOUNDARY\n1,1,6\n")
    shell = ("*NODE,NSET=NALL\n1,0.,0.,0.\n2,1.,0.,0.\n3,1.,1.,0.\n4,0.,1.,0.\n"
             "5,0.5,0.,0.\n6,1.,0.5,0.\n7,0.5,1.,0.\n8,0.,0.5,0.\n"
             "*ELEMENT,TYPE=S8R,ELSET=E\n1,1,2,3,4,5,6,7,8\n"
             "*MATERIAL,NAME=M\n*ELASTIC\n210000.,0.3\n"
             "*SHELL SECTION,ELSET=E,MATERIAL=M\n0.1\n"
             "*BOUNDARY\n1,1,6\n4,1,6\n8,1,6\n")
    elastic = "210000.,0.3"
    plastic = elastic + "\n*PLASTIC\n1.e9,0.\n1.1e9,1."
    beam_output = "*EL FILE,SECTION FORCES,OUTPUT=2D\nS\n"

    def step(load, output, parameter=""):
        return (f"*STEP{parameter}\n*STATIC\n1.,1.\n*CLOAD\n{load}\n{output}"
                "*END STEP\n")

    def stresses(frd):
        block = frd[frd.rindex(" -4  STRESS"):].split(" -3")[0]
        return {int(line[3:13]): [float(line[k:k + 12]) for k in range(13, 85, 12)]
                for line in block.splitlines() if line.startswith(" -1")}

    for material in (elastic, plastic):
        for first in ("5,2,0.1", "5,3,-0.1", "5,2,0."):
            frd = execute(ccx, beam.format(material, "RECT")
                          + step(first, beam_output) + step("5,2,0.2\n5,3,0.",
                                                            beam_output), "frd")
            forces = stresses(frd)
            assert sorted(forces) == [1, 2, 3, 4, 5]
            for n, actual in forces.items():
                moment = 0.2 * (2. - 0.5 * (n - 1))
                for a, b in zip(actual, (0., -0.2, 0., 0., moment, 0.)):
                    assert abs(a - b) < 2e-4, f"beam, node {n}: {actual}"

    # A geometrically nonlinear step uses the deformed section.
    frd = execute(ccx, beam.format(elastic, "RECT")
                  + step("5,2,0.5", beam_output, ",NLGEOM"), "frd")
    assert stresses(frd)[5][2] > 0.1

    # Other outputs: step 2 must be the same after another step 1.
    for name, model, output, load in (
            ("SBEAM", beam.format(elastic, "CIRC"), "*EL PRINT,ELSET=E\nSBEAM\n",
             "5,2,20.\n"),
            ("RM", shell, "*NODE PRINT,NSET=NALL\nRM\n", "3,3,20.\n")):
        results = []
        for factor in (0., -2.):
            first = load.replace("20.", str(20. * factor))
            dat = execute(ccx, model + step(first, "") + step(load, output))
            results.append([float(x) for x in re.findall(
                r"-?\d\.\d+E[+-]\d+", dat)])
        size = max(map(abs, results[0]))
        assert len(results[0]) == len(results[1]) > 10 and size > 1e-3, name
        for a, b in zip(*results):
            assert abs(a - b) < 1e-5 * size, f"{name}: {a}, {b}"

    # *EL VTU: the stresses are proportional to the load.
    largest = []
    for load in (0.02, 20.):
        vtu = execute(ccx, beam.format(elastic, "CIRC")
                      + step(f"5,2,{load}", "*EL VTU,ELSET=E\nS\n"),
                      "_E_beams.1.vtu")
        values = re.search(r'Name="S"[^>]*>([^<]*)<', vtu).group(1).split()
        largest.append(max(abs(float(x)) for x in values) / load)
    close(largest[1], largest[0], 1e-4, "*EL VTU")


TESTS = (kinematic_hardening, norton_units, prescribed_springs, plane_mass,
         reduced_integration_mass, mixed_orientation, collapsed_tied_element,
         cyclic_symmetry_mpcs, contact_with_knot, perturbation_reference,
         nonlinear_springs, undeformed_sections)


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
