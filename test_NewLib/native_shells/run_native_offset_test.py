#!/usr/bin/env python3
"""Check OFFSET of native S3 and S4 shells on curved and tapered shells.

The same physical shell is modelled with the nodes on its outer surface
(OFFSET=0.5) and with the nodes at mid-thickness (no offset). All loads act at
the centre of mass (gravity), so that both models must give the same result:

* frequencies, buckling loads (also after an NLGEOM step) and large deflections of a cylindrical, a
  spherical and a tapered flat panel;
* a skin with a perpendicular web: the web does not change the normals of the
  skin, whose stress under uniform strain stays exact.
"""

from __future__ import annotations

import argparse
import math
import re
import tempfile
from pathlib import Path

from run_native_lamina_test import FORM, Vector, check, grid, solve, table
from run_native_laminate_test import factors, frequencies

RADIUS = 100.0


def cylinder(s: float, t: float) -> tuple[Vector, Vector, float]:
    a = math.pi / 3 * t
    n = [0.0, math.sin(a), math.cos(a)]
    return [80.0 * s, RADIUS * n[1], RADIUS * n[2]], n, 5.0


def sphere(s: float, t: float) -> tuple[Vector, Vector, float]:
    a, b = 0.8 * (s - 0.5), 0.8 * (t - 0.5)
    n = [math.sin(a), math.cos(a) * math.sin(b), math.cos(a) * math.cos(b)]
    return [RADIUS * v for v in n], n, 5.0


def taper(s: float, t: float) -> tuple[Vector, Vector, float]:
    return [80.0 * s, 60.0 * t, 0.0], [0.0, 0.0, 1.0], 6.0 - 4.0 * s


def panel(kind: str, shape, n: int, outer: bool, clamp_all: bool) -> tuple[list[str], int]:
    """Input lines up to the steps; node at the middle of the free edge or panel."""
    square, elements = grid(kind, n, n, 1.0, 1.0)
    points, thick = [], []
    for s, t, _ in square:
        p, normal, h = shape(s, t)
        points.append(p if outer else [a - h / 2 * b for a, b in zip(p, normal)])
        thick.append(h)
    a, b, c = (points[k - 1] for k in elements[0][:3])
    u, v = [q - p for p, q in zip(a, b)], [q - p for p, q in zip(a, c)]
    up = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    if sum(p * q for p, q in zip(up, shape(0.0, 0.0)[1])) < 0:
        elements = [tuple(reversed(e)) for e in elements]
    lines = ["*NODE,NSET=N"] + [f"{k + 1}," + ",".join(f"{v:.14g}" for v in p) for k, p in enumerate(points)]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"] + [f"{k + 1}," + ",".join(map(str, e)) for k, e in enumerate(elements)]
    lines += ["*MATERIAL,NAME=M", "*ELASTIC", "70000.,0.3", "*DENSITY", "2.7e-9"]
    section = f"*SHELL SECTION,ELSET=E,MATERIAL=M,OFFSET={0.5 if outer else 0.0}{FORM[kind]}"
    if len(set(thick)) > 1:
        lines += [section + ",NODAL THICKNESS", "1.", "*NODAL THICKNESS"]
        lines += [f"{k + 1},{h:.14g}" for k, h in enumerate(thick)]
    else:
        lines += [section, f"{thick[0]}"]
    lines.append("*BOUNDARY")
    for k, (s, t, _) in enumerate(square):
        if s == 0.0 or clamp_all and (s == 1.0 or t in (0.0, 1.0)):
            lines.append(f"{k + 1},1,6")
    middle = n // 2 * (n + 1) + (n // 2 if clamp_all else n) + 1
    return lines, middle


def compare(exe: Path, folder: Path, kind: str, name: str, shape, n: int, nlgeom: bool, tolerance: float) -> None:
    results = {}
    push = "-1.,0.,0." if name == "taper" else "0.,0.,-1."  # a flat plate buckles in its plane only
    for outer in (True, False):
        job = f"{name}_{kind}_{int(outer)}"
        lines, node = panel(kind, shape, n, outer, False)
        f = frequencies(solve(exe, folder, job, lines + ["*STEP", "*FREQUENCY", "4", "*END STEP"]))[0]
        clamped, _ = panel(kind, shape, n, outer, True)
        dat = solve(exe, folder, job, clamped + ["*STEP", "*BUCKLE", "3", "*DLOAD", f"E,GRAV,1e8,{push}", "*END STEP"])
        b = [min(v for v in factors(dat)[0] if v > 0)]
        u: list[float] = []
        if nlgeom:
            preload = ["*STEP,NLGEOM,INC=100", "*STATIC", "0.25,1.", "*DLOAD", f"E,GRAV,{2.5e7 * b[0]:.12g},{push}",
                       "*END STEP", "*STEP,PERTURBATION", "*BUCKLE", "3", "*DLOAD", f"E,GRAV,1e8,{push}", "*END STEP"]
            b.append(min(v for v in factors(solve(exe, folder, job, clamped + preload))[0] if v > 0))
            step = ["*STEP,NLGEOM,INC=100", "*STATIC", "0.25,1.", "*DLOAD", "E,GRAV,4e8,0.,0.,-1.",
                    "*NODE PRINT,NSET=N,FREQUENCY=100", "U", "*END STEP"]
            row = table(solve(exe, folder, job, lines + step), "displacements")[node]
            # the outer point follows the rotation of the normal
            normal, h = shape(1.0, 0.5)[1:]
            u = [turned(normal, row[3:6])[k] for k in (0, 2)]
            u.append(row[2] - (h / 2 * (turned(normal, row[3:6])[2] - normal[2]) if outer else 0.0))
        results[outer] = f, b, u
    (f1, b1, u1), (f0, b0, u0) = results[True], results[False]
    frequency = max(abs(a / b - 1) for a, b in zip(f1, f0))
    buckling = max(abs(p / q - 1) for p, q in zip(b1, b0))
    text = f"{kind} {name}, nodes on the outer surface or at mid-thickness: frequencies differ by {frequency:.1e}, " \
           f"buckling loads by {buckling:.1e}"
    bend = 0.0
    if nlgeom:
        bend = abs(u1[2] / u0[2] - 1)
        text += f", NLGEOM deflection {u0[2]:.3g} by {bend:.1e}"
    check(len(f1) == len(f0) == 4 and max(frequency, buckling, bend) < tolerance, text)


def turned(v: Vector, r: Vector) -> Vector:
    """Vector v after the rotation vector r."""
    angle = math.sqrt(sum(x * x for x in r))
    if angle < 1e-12:
        return v[:]
    k = [x / angle for x in r]
    cross = [k[1] * v[2] - k[2] * v[1], k[2] * v[0] - k[0] * v[2], k[0] * v[1] - k[1] * v[0]]
    dot = sum(a * b for a, b in zip(k, v))
    c, s = math.cos(angle), math.sin(angle)
    return [v[i] * c + cross[i] * s + k[i] * dot * (1 - c) for i in range(3)]


def web(exe: Path, folder: Path, kind: str) -> None:
    points, elements = grid(kind, 4, 4, 4.0, 4.0)
    first = len(points)
    for j in range(1, 3):
        points += [[float(i), 2.0, -float(j)] for i in range(5)]

    def node(i: int, j: int) -> int:
        return 10 + i + 1 if j == 0 else first + 5 * (j - 1) + i + 1

    skin = len(elements)
    for j in range(2):
        for i in range(4):
            q = (node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1))
            elements += [q] if kind == "S4" else [q[:3], (q[0], q[2], q[3])]
    lines = ["*NODE,NSET=N"] + [f"{k + 1}," + ",".join(f"{v:.14g}" for v in p) for k, p in enumerate(points)]
    for name, group, start in (("SKIN", elements[:skin], 1), ("WEB", elements[skin:], skin + 1)):
        lines += [f"*ELEMENT,TYPE={kind},ELSET={name}"]
        lines += [f"{start + k}," + ",".join(map(str, e)) for k, e in enumerate(group)]
    lines += ["*MATERIAL,NAME=M", "*ELASTIC", "70000.,0.3"]
    for name in ("SKIN", "WEB"):
        lines += [f"*SHELL SECTION,ELSET={name},MATERIAL=M,OFFSET=0.5{FORM[kind]}", "0.5"]
    lines += ["*STEP", "*STATIC", "*BOUNDARY"]
    for k, p in enumerate(points):
        lines += [f"{k + 1},1,1,{1e-3 * p[0]:.14g}", f"{k + 1},2,6"]
    dat = solve(exe, folder, f"web_{kind}", lines + ["*EL PRINT,ELSET=SKIN,GLOBAL=YES", "S", "*END STEP"])
    exact = 70.0 / 0.91
    rows = [[float(v) for v in line.split()[2:8]] for line in dat[dat.rindex(" stresses"):].splitlines()[2:]
            if re.match(r"\s*\d+\s+\d+\s", line)]
    error = max(max(abs(r[0] - exact), abs(r[1] - 0.3 * exact), *(abs(v) for v in r[2:])) for r in rows) / exact
    check(len(rows) == skin * (8 if kind == "S4" else 6) and error < 1e-6,
          f"{kind} skin with OFFSET and a perpendicular web: stress under uniform strain, error {error:.1e}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx-offset-") as temp:
        folder = Path(temp)
        for kind in ("S3", "S4"):
            compare(exe, folder, kind, "cylinder", cylinder, 24, True, 5e-3)
            compare(exe, folder, kind, "sphere", sphere, 24, True, 5e-3)
            # S3 has no NLGEOM with variable nodal thickness
            compare(exe, folder, kind, "taper", taper, 16, kind == "S4", 5e-3)
            web(exe, folder, kind)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
