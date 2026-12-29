#!/usr/bin/env python3
"""Check native S3/S4 *EL PRINT output, S4 shear stress, OFFSET and convergence.

* A uniform membrane strain on skew (parallelogram) elements gives the exact
  S and E at every printed section point.
* Membrane patch test: with free interior nodes and trapezoidal or irregular
  elements, a uniform strain must be reproduced exactly.
* COORD prints the section points on the bottom and top surface, with OFFSET.
* The mean transverse shear stress of a cantilever balances the tip load.
* NLGEOM with OFFSET matches the linear result at small load, and at large
  rotation the midsurface shape does not depend on where the nodes are.
* NLGEOM stresses follow the turned shell, also in the output at the end of the
  step (FREQUENCY larger than the number of increments).
* A strip deflects the same if solid blocks elsewhere in the model are in contact
  (the matrix structure is rebuilt then).
* S4 with NLGEOM converges for a large deflection in millimetres.
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path

E, NU = 210000.0, 0.3
FORM = {"S3": "MITC3+", "S4": "MITC4+"}
POINTS = {"S3": 6, "S4": 8}


def solve(exe: Path, folder: Path, job: str, lines: list[str]) -> str:
    (folder / f"{job}.inp").write_text("\n".join(lines) + "\n")
    result = subprocess.run([str(exe), job], cwd=folder, capture_output=True,
                            text=True, check=False, timeout=600)
    if result.returncode or "Job finished" not in result.stdout:
        raise AssertionError(f"{job} failed: {result.stdout[-1500:]}")
    return (folder / f"{job}.dat").read_text()


def table(dat: str, title: str, keys: int) -> dict[tuple[int, ...], list[float]]:
    """Last printed table whose heading contains `title`."""
    block = dat[dat.rindex(title):].split("\n", 1)[1]
    rows = {}
    for line in block.splitlines():
        if not line.strip():
            if rows:
                break
            continue
        if not re.match(r"\s*\d", line):
            break
        f = line.split()
        rows[tuple(map(int, f[:keys]))] = [float(x) for x in f[keys:]]
    return rows


def strip(kind: str, nx: int, ny: int, length: float, width: float,
          thick: float, skew: float = 0.0, offset: float = 0.0) -> tuple[dict, list[str]]:
    xy = {1 + i + (nx + 1) * j: (length * i / nx + skew * width * j / ny, width * j / ny)
          for j in range(ny + 1) for i in range(nx + 1)}
    elements = []
    for j in range(ny):
        for i in range(nx):
            a = 1 + i + (nx + 1) * j
            q = (a, a + 1, a + nx + 2, a + nx + 1)
            elements += [q] if kind == "S4" else [q[:3], (q[0], q[2], q[3])]
    lines = ["*NODE,NSET=N"] + [f"{n},{x:.12g},{y:.12g},0." for n, (x, y) in xy.items()]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"]
    lines += [f"{k + 1}," + ",".join(map(str, e)) for k, e in enumerate(elements)]
    lines += [f"*SHELL SECTION,ELSET=E,MATERIAL=M,FORM={FORM[kind]},OFFSET={offset}",
              f"{thick}", "*MATERIAL,NAME=M", "*ELASTIC", f"{E},{NU}"]
    return xy, lines


def check(ok: bool, text: str) -> None:
    if not ok:
        raise AssertionError(text)
    print("PASS", text)


def patch(exe: Path, folder: Path, kind: str, nlgeom: bool) -> None:
    xy, lines = strip(kind, 3, 3, 3.0, 2.0, 0.1, skew=0.8)
    exx, eyy, gxy = 1e-5, -2e-6, 6e-6
    lines += ["*STEP" + (",NLGEOM" if nlgeom else ""), "*STATIC", "1.,1.", "*BOUNDARY"]
    for n, (x, y) in xy.items():
        lines += [f"{n},1,1,{exx * x + gxy / 2 * y:.12g}",
                  f"{n},2,2,{gxy / 2 * x + eyy * y:.12g}", f"{n},3,6"]
    lines += ["*EL PRINT,ELSET=E,GLOBAL=YES", "S,E,ME", "*END STEP"]
    dat = solve(exe, folder, f"patch_{kind}_{int(nlgeom)}", lines)
    c = E / (1 - NU**2)
    stress = [c * (exx + NU * eyy), c * (eyy + NU * exx), 0, E / (2 + 2 * NU) * gxy, 0, 0]
    strain = [exx, eyy, -NU / (1 - NU) * (exx + eyy), gxy / 2, 0, 0]
    count = (9 if kind == "S4" else 18) * POINTS[kind]
    for title, exact in (("stresses", stress), ("strains", strain), ("mechanical strains", strain)):
        rows = table(dat, title, 2)
        error = max(abs(a - b) for r in rows.values() for a, b in zip(r, exact)) / max(map(abs, exact))
        check(len(rows) == count and error < 1e-4,
              f"{kind} {'NLGEOM' if nlgeom else 'linear'} skew patch {title}: "
              f"{len(rows)} points, error {error:.1e}")


def irregular_patch(exe: Path, folder: Path, kind: str) -> None:
    pts = [(0, 0), (4, 0), (4, 2), (0, 2), (1.1, 0.4), (2.9, 0.7), (2.4, 1.6), (0.8, 1.3)]
    quads = [(1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (4, 1, 5, 8), (5, 6, 7, 8)]
    elements = quads if kind == "S4" else [t for a, b, c, d in quads
                                           for t in ((a, b, c), (a, c, d))]
    exx, eyy, gxy = 1e-3, -2e-4, 6e-4
    lines = ["*NODE,NSET=N"] + [f"{n + 1},{x},{y},0." for n, (x, y) in enumerate(pts)]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"]
    lines += [f"{k + 1}," + ",".join(map(str, e)) for k, e in enumerate(elements)]
    lines += [f"*SHELL SECTION,ELSET=E,MATERIAL=M,FORM={FORM[kind]}", "0.1",
              "*MATERIAL,NAME=M", "*ELASTIC", f"{E},{NU}", "*STEP", "*STATIC", "1.,1.",
              "*BOUNDARY", "N,3,6"]
    for n, (x, y) in enumerate(pts[:4]):
        lines += [f"{n + 1},1,1,{exx * x + gxy / 2 * y:.12g}",
                  f"{n + 1},2,2,{gxy / 2 * x + eyy * y:.12g}"]
    lines += ["*EL PRINT,ELSET=E,GLOBAL=YES", "S", "*END STEP"]
    rows = table(solve(exe, folder, f"irregular_{kind}", lines), "stresses", 2)
    c = E / (1 - NU**2)
    exact = [c * (exx + NU * eyy), c * (eyy + NU * exx), 0, E / (2 + 2 * NU) * gxy, 0, 0]
    error = max(abs(a - b) for r in rows.values() for a, b in zip(r, exact)) / max(exact)
    check(error < 1e-5, f"{kind} linear membrane patch test, irregular elements: error {error:.1e}")


def coordinates(exe: Path, folder: Path, kind: str) -> None:
    xy, lines = strip(kind, 1, 1, 2.0, 1.0, 0.2, offset=0.5)
    lines += ["*BOUNDARY", "N,1,6", "*STEP", "*STATIC", "*EL PRINT,ELSET=E", "COORD", "*END STEP"]
    rows = table(solve(exe, folder, f"coord_{kind}", lines), "global coordinates", 2)
    # OFFSET=0.5 puts the reference (node) surface on the top surface.
    z = {round(r[2], 9) for r in rows.values()}
    if kind == "S4":
        g = 0.5 / 3**0.5
        expected = [2 * (0.5 - g), 0.5 - g]
    else:
        expected = [2 * 5 / 6, 1 / 6]  # nodes (0,0),(2,0),(2,1); r=2/3, s=1/6
    first = rows[(1, 1)]
    check(z == {-0.2, 0.0} and max(abs(a - b) for a, b in zip(first, expected)) < 1e-5,
          f"{kind} COORD section points, OFFSET=0.5: z={sorted(z)}")


def shear(exe: Path, folder: Path, kind: str) -> None:
    length, width, thick, force = 10.0, 2.0, 0.5, 0.01
    for nlgeom in (False, True):
        _, lines = strip(kind, 10, 2, length, width, thick)
        lines += ["*BOUNDARY", "1,1,6", "12,1,6", "23,1,6",
                  "*STEP" + (",NLGEOM" if nlgeom else ""), "*STATIC", "1.,1.", "*CLOAD"]
        lines += [f"{n},3,{force * w}" for n, w in ((11, 0.25), (22, 0.5), (33, 0.25))]
        lines += ["*EL PRINT,ELSET=E,GLOBAL=YES", "S", "*END STEP"]
        rows = table(solve(exe, folder, f"shear_{kind}_{int(nlgeom)}", lines), "stresses", 2)
        mean = sum(r[4] for r in rows.values()) / len(rows)
        exact = force / (width * thick)
        check(abs(mean / exact - 1) < 1e-3,
              f"{kind} {'NLGEOM' if nlgeom else 'linear'} mean SXZ / (F/A) = {mean / exact:.5f}")


def offset(exe: Path, folder: Path, kind: str) -> None:
    tips = []
    for nlgeom in (False, True):
        _, lines = strip(kind, 8, 2, 10.0, 2.0, 0.5, offset=0.5)
        lines += ["*BOUNDARY", "1,1,6", "10,1,6", "19,1,6",
                  "*STEP" + (",NLGEOM" if nlgeom else ""), "*STATIC", "1.,1.", "*CLOAD"]
        lines += [f"{n},{d},{f * w}" for n, w in ((9, 0.25), (18, 0.5), (27, 0.25))
                  for d, f in ((1, 0.05), (3, 0.001))]
        lines += ["*NODE PRINT,NSET=N", "U", "*END STEP"]
        dat = solve(exe, folder, f"offset_{kind}_{int(nlgeom)}", lines)
        tips.append(table(dat, "displacements", 1)[(18,)][2])
    check(abs(tips[1] / tips[0] - 1) < 2e-3,
          f"{kind} OFFSET=0.5 NLGEOM/linear tip deflection {tips[1] / tips[0]:.5f}")


def rotate(theta: list[float], d: float) -> list[float]:
    """Rotate the vector (0, 0, d) with a rotation vector."""
    x, y, z = theta
    t = math.sqrt(x * x + y * y + z * z)
    a, b = math.sin(t) / t, (1 - math.cos(t)) / t**2
    return [d * (a * y + b * x * z), d * (-a * x + b * y * z), d * (1 - b * (x * x + y * y))]


def offset_rotation(exe: Path, folder: Path, kind: str, load: str) -> None:
    """Self-weight acts at the midsurface and a moment has no arm, so the
    midsurface must bend the same way for nodes on any surface."""
    thick, mid, iterations = 0.5, [], []
    for off in (0.0, 0.5, -0.5):
        _, lines = strip(kind, 20, 1, 10.0, 1.0, thick, offset=off)
        lines[lines.index("*ELASTIC"):lines.index("*ELASTIC")] = ["*DENSITY", "1."]
        lines += ["*BOUNDARY", "1,1,6", "22,1,6", "*STEP,NLGEOM,INC=200", "*STATIC", "0.1,1.,1e-5,0.1"]
        lines += (["*DLOAD", "E,GRAV,40.,0.,0.,-1."] if load == "weight" else
                  ["*CLOAD", "21,5,300.", "42,5,300."])
        lines += ["*NODE PRINT,NSET=N,FREQUENCY=1000", "U", "*END STEP"]
        dat = solve(exe, folder, f"offrot_{kind}_{load}_{off}".replace(".", "p"), lines)
        u = table(dat, "displacements", 1)[(21,)]
        d = -off * thick
        r = rotate(u[3:], d)
        mid.append([u[0] + r[0], u[1] + r[1], u[2] + r[2] - d])
    err = max(abs(a - b) for m in mid[1:] for a, b in zip(m, mid[0]))
    turn = math.sqrt(sum(x * x for x in u[3:]))
    check(turn > 0.8 and err < 1e-3 * thick,
          f"{kind} OFFSET, {load}: tip rotation {turn:.2f} rad, midsurface difference {err / thick:.1e} h")


def turned_stress(exe: Path, folder: Path, kind: str) -> None:
    """Stretch a strip by 0.1% while turning it by 90 degrees about y."""
    xy, lines = strip(kind, 1, 1, 2.0, 1.0, 0.1)
    lines[lines.index("*ELASTIC") + 1] = "1000.,0."
    steps = 40
    for name, f in (("C", lambda t: 1 - math.cos(math.pi / 2 * t)), ("S", lambda t: math.sin(math.pi / 2 * t))):
        pairs = [f"{k / steps:.6g},{f(k / steps):.10g}" for k in range(steps + 1)]
        lines += [f"*AMPLITUDE,NAME={name}"] + [",".join(pairs[k:k + 4]) for k in range(0, steps + 1, 4)]
    lines += ["*STEP,NLGEOM,INC=100", "*STATIC,DIRECT", "0.05,1.", "*BOUNDARY,AMPLITUDE=C"]
    lines += [f"{n},1,1,{-x}" for n, (x, _) in xy.items()] + ["*BOUNDARY,AMPLITUDE=S"]
    lines += [f"{n},3,3,{-1.001 * x}" for n, (x, _) in xy.items()] + ["*BOUNDARY"]
    lines += [f"{n},5,5,{math.pi / 2:.14g}" for n in xy] + ["1,2,2", "2,2,2", "1,4,4", "3,4,4", "1,6,6", "3,6,6"]
    for system, exact in (("YES", (0, 0, 1.0015, 0, 0, 0)), ("NO", (1.0015, 0, 0, 0, 0, 0))):
        dat = solve(exe, folder, f"turned_{kind}",
                    lines + [f"*EL PRINT,ELSET=E,GLOBAL={system},FREQUENCY=100", "S", "*END STEP"])
        dat = re.sub(r" _shell_\d+", "", dat)  # name of the local system
        rows = table(dat, "stresses", 2)
        error = max(abs(v - e) for row in rows.values() for v, e in zip(row, exact))
        check(len(rows) in (8, 12) and error < 1e-4,
              f"{kind} NLGEOM stress of a strip turned by 90 degrees, GLOBAL={system}: error {error:.1e}")


def beside_contact(exe: Path, folder: Path, kind: str) -> None:
    tips = []
    for contact in (False, True):
        xy, lines = strip(kind, 20, 1, 10.0, 1.0, 0.1)
        if contact:
            blocks = [(20 + x, y, z) for x, y, z in
                      [(x, y, z) for z in (0, 1) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))]
                      + [(x, y, z) for z in (1, 2) for x, y in ((0.1, 0.1), (0.9, 0.1), (0.9, 0.9), (0.1, 0.9))]]
            lines += ["*NODE,NSET=B"] + [f"{101 + k},{x},{y},{z}" for k, (x, y, z) in enumerate(blocks)]
            lines += ["*ELEMENT,TYPE=C3D8,ELSET=BLOCK", "101," + ",".join(map(str, range(101, 109))),
                      "102," + ",".join(map(str, range(109, 117))), "*SOLID SECTION,ELSET=BLOCK,MATERIAL=M",
                      "*SURFACE,NAME=MASTER", "101,S2", "*SURFACE,NAME=SLAVE", "102,S1",
                      "*SURFACE INTERACTION,NAME=I", "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR", "1.E6,1.",
                      "*FRICTION", "0.3,1.E5", "*CONTACT PAIR,INTERACTION=I,TYPE=SURFACE TO SURFACE", "SLAVE,MASTER",
                      "*BOUNDARY", "101,1,3", "102,1,3", "103,1,3", "104,1,3"]
            lines += [f"{n},1,2" for n in range(113, 117)]
        lines += ["*BOUNDARY", "1,1,6", "22,1,6", "*STEP,NLGEOM,INC=300", "*STATIC", "0.1,1.,1e-6,0.1",
                  "*CLOAD", "21,3,0.6", "42,3,0.6"]
        lines += [f"{n},3,-100." for n in range(113, 117)] if contact else []
        lines += ["*NODE PRINT,NSET=N,FREQUENCY=1000", "U", "*END STEP"]
        tips.append(table(solve(exe, folder, f"beside_{kind}_{int(contact)}", lines), "displacements", 1)[(21,)][2])
    check(tips[0] > 5 and abs(tips[1] / tips[0] - 1) < 1e-3,
          f"{kind} deflection with contact elsewhere in the model: {tips[1]:.4f}, without {tips[0]:.4f}")


def elastica(exe: Path, folder: Path) -> None:
    length, width, thick = 1000.0, 1000 / 6, 10.0
    ei = E * width * thick**3 / 12
    _, lines = strip("S4", 12, 2, length, width, thick)
    lines[-1] = f"{E},0."
    lines += ["*BOUNDARY", "1,1,6", "14,1,6", "27,1,6", "*STEP,NLGEOM,INC=100",
              "*STATIC", "0.1,1.,1e-5,0.2", "*CLOAD"]
    lines += [f"{n},3,{5 * ei / length**2 * w:.12g}" for n, w in ((13, 0.25), (26, 0.5), (39, 0.25))]
    lines += ["*NODE PRINT,NSET=N", "U", "*END STEP"]
    tip = table(solve(exe, folder, "elastica", lines), "displacements", 1)[(26,)][2] / length
    check(abs(tip / 0.7138 - 1) < 0.005,
          f"S4 large deflection in mm, PL2/EI=5: w/L={tip:.4f} (exact 0.7138)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx-shell-output-") as temp:
        folder = Path(temp)
        for kind in ("S3", "S4"):
            for nlgeom in (False, True):
                patch(exe, folder, kind, nlgeom)
            irregular_patch(exe, folder, kind)
            coordinates(exe, folder, kind)
            shear(exe, folder, kind)
            offset(exe, folder, kind)
            turned_stress(exe, folder, kind)
            beside_contact(exe, folder, kind)
            offset_rotation(exe, folder, kind, "weight")
            offset_rotation(exe, folder, kind, "moment")
        elastica(exe, folder)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
