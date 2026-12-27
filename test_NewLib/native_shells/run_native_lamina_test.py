#!/usr/bin/env python3
"""Check a single orthotropic lamina with *ORIENTATION on native S3 and S4 shells.

* Off-axis tension: the textbook strains (with shear coupling) of a ply at an
  angle must give a pure axial stress, on an irregular mesh in a tilted plane.
* Simply supported orthotropic plate under pressure and in uniaxial buckling
  against the series solution of first-order shear deformation theory.
* An isotropic material entered as engineering constants matches *ELASTIC.
* Large deflection of an off-axis cantilever (bend-twist coupling) against the
  expanded S8R element.
* If the first axis of the *ORIENTATION is normal to the shell, the third axis
  is the material axis, as for the expanded shells.
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path

# E1, E2, E3, nu12, nu13, nu23, G12, G13, G23 of a carbon/epoxy ply, in MPa
PLY = (140000.0, 10000.0, 10000.0, 0.30, 0.30, 0.45, 5000.0, 5000.0, 3400.0)
FORM = {"S3": ",FORM=MITC3+", "S4": ",FORM=MITC4+", "S8R": ""}

Vector = list[float]


def check(ok: bool, text: str) -> None:
    if not ok:
        raise AssertionError(text)
    print("PASS " + text)


def material(constants: tuple[float, ...]) -> list[str]:
    if len(constants) == 2:
        return ["*MATERIAL,NAME=M", "*ELASTIC", "{},{}".format(*constants), "*DENSITY", "1.6E-9"]
    values = [f"{v:.12g}" for v in constants]
    return ["*MATERIAL,NAME=M", "*ELASTIC,TYPE=ENGINEERING CONSTANTS", ",".join(values[:8]), values[8],
            "*DENSITY", "1.6E-9"]


def deck(kind: str, points: list[Vector], elements: list[tuple[int, ...]], thick: float,
         constants: tuple[float, ...], axes: tuple[Vector, Vector] | None) -> list[str]:
    lines = ["*NODE,NSET=N"] + [f"{i + 1}," + ",".join(f"{v:.14g}" for v in p) for i, p in enumerate(points)]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"]
    lines += [f"{i + 1}," + ",".join(map(str, e)) for i, e in enumerate(elements)]
    lines += material(constants)
    orientation = ""
    if axes:
        lines += ["*ORIENTATION,NAME=PLY", ",".join(f"{v:.14g}" for v in axes[0] + axes[1])]
        orientation = ",ORIENTATION=PLY"
    return lines + [f"*SHELL SECTION,ELSET=E,MATERIAL=M{orientation}{FORM[kind]}", f"{thick}"]


def run(exe: Path, folder: Path, job: str, lines: list[str]) -> tuple[bool, str, str]:
    (folder / f"{job}.inp").write_text("\n".join(lines) + "\n")
    result = subprocess.run([str(exe), job], cwd=folder, capture_output=True, text=True,
                            check=False, timeout=900)
    dat = folder / f"{job}.dat"
    ok = result.returncode == 0 and "Job finished" in result.stdout
    return ok, dat.read_text() if dat.exists() else "", result.stdout


def solve(exe: Path, folder: Path, job: str, lines: list[str]) -> str:
    ok, dat, log = run(exe, folder, job, lines)
    if not ok:
        raise AssertionError(f"{job} failed: {log[-1500:]}")
    return dat


def table(dat: str, title: str, keys: int = 1) -> dict[int | tuple[int, ...], Vector]:
    rows = {}
    for line in dat[dat.rindex(title):].splitlines()[1:]:
        if not line.strip():
            if rows:
                break
            continue
        if not re.match(r"\s*\d", line):
            break
        f = line.split()
        key = tuple(map(int, f[:keys]))
        rows[key if keys > 1 else key[0]] = [float(v) for v in f[keys:]]
    return rows


def grid(kind: str, nx: int, ny: int, lx: float, ly: float) -> tuple[list[Vector], list[tuple[int, ...]]]:
    points = [[lx * i / nx, ly * j / ny, 0.0] for j in range(ny + 1) for i in range(nx + 1)]
    elements = []
    for j in range(ny):
        for i in range(nx):
            a = 1 + i + (nx + 1) * j
            q = (a, a + 1, a + nx + 2, a + nx + 1)
            elements += [q] if kind == "S4" else [q[:3], (q[0], q[2], q[3])]
    return points, elements


def matvec(a: list[Vector], v: Vector) -> Vector:
    return [sum(x * y for x, y in zip(row, v)) for row in a]


def rotation(axis: Vector, angle: float) -> list[Vector]:
    n = math.sqrt(sum(v * v for v in axis))
    x, y, z = (v / n for v in axis)
    c, s = math.cos(angle), math.sin(angle)
    return [[c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
            [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
            [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]]


def off_axis(exe: Path, folder: Path, kind: str, degrees: float, nlgeom: bool) -> None:
    e1, e2, _, nu12, _, _, g12, _, _ = PLY
    t = math.radians(degrees)
    c, s, stress = math.cos(t), math.sin(t), 1.0
    ex = 1 / (c**4 / e1 + (1 / g12 - 2 * nu12 / e1) * c**2 * s**2 + s**4 / e2)
    ey = stress * (-nu12 / e1 * (c**4 + s**4) + (1 / e1 + 1 / e2 - 1 / g12) * c**2 * s**2)
    gxy = stress * ((2 / e1 + 2 * nu12 / e1 - 1 / g12) * c**3 * s - (2 / e2 + 2 * nu12 / e1 - 1 / g12) * c * s**3)
    points, elements = grid(kind, 4, 3, 4.0, 3.0)
    edge = []
    for k, p in enumerate(points):
        if p[0] in (0.0, 4.0) or p[1] in (0.0, 3.0):
            edge.append(k)
        else:
            p[0] += 0.3 * math.sin(5 * k)
            p[1] += 0.3 * math.cos(7 * k)
    turn = rotation([1.0, 2.0, -0.5], 0.8)
    lines = deck(kind, [matvec(turn, p) for p in points], elements, 0.2, PLY,
                 (matvec(turn, [c, s, 0.0]), matvec(turn, [-s, c, 0.0])))
    lines += ["*STEP,NLGEOM" if nlgeom else "*STEP", "*STATIC", "1.,1.", "*BOUNDARY"]
    for k in edge:
        x, y, _ = points[k]
        u = matvec(turn, [stress / ex * x + gxy / 2 * y, gxy / 2 * x + ey * y, 0.0])
        lines += [f"{k + 1},{d + 1},{d + 1},{u[d]:.14g}" for d in range(3)]
    lines += ["*EL PRINT,ELSET=E,GLOBAL=YES", "S", "*EL FILE,GLOBAL=NO", "S,E,SPOS", "*END STEP"]
    dat = solve(exe, folder, f"offaxis_{kind}_{int(degrees)}_{int(nlgeom)}", lines)
    n = [row[0] for row in turn]
    exact = [stress * n[a] * n[b] for a, b in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))]
    error = max(abs(a - b) for row in table(dat, "stresses", 2).values() for a, b in zip(row, exact))
    if not nlgeom:
        frd = (folder / f"offaxis_{kind}_{int(degrees)}_0.frd").read_text()
        local = [stress * c * c, stress * s * s, 0.0, -stress * c * s]
        plane = [local[0] / e1 - nu12 * local[1] / e1, local[1] / e2 - nu12 * local[0] / e1, 0.0, local[3] / g12 / 2]
        for name, reference in (("STRESS", local), ("STRPOS", local), ("TOSTRAIN", plane)):
            block = frd[re.search(rf" -4  {name}\s", frd).start():].split("\n -3")[0].splitlines()
            rows = [[float(r[13 + 12 * k:25 + 12 * k]) for k in range(4)] for r in block if r.startswith(" -1")]
            off = max(abs(r[k] - reference[k]) for r in rows for k in (0, 1, 3)) / max(map(abs, reference))
            check(len(rows) == len(points) and off < 2e-4,
                  f"{kind} ply at {degrees:g} deg: {name} in material axes in the .frd file, error {off:.1e}")
    # NLGEOM: small terms of the order of the strain remain
    check(error < (2e-3 if nlgeom else 1e-5) * stress,
          f"{kind} {'NLGEOM' if nlgeom else 'linear'} ply at {degrees:g} deg in tension: stress error {error:.1e}")


def plate_stiffness(a: float, b: float, h: float, ply90: bool, m: int, n: int) -> float:
    """Load per deflection amplitude of mode (m,n), first-order shear theory."""
    e1, e2, _, nu12, _, _, g12, g13, g23 = PLY
    if ply90:
        e1, e2, nu12, g13, g23 = e2, e1, nu12 * e2 / e1, g23, g13
    q = 1 - nu12**2 * e2 / e1
    i = h**3 / 12
    d11, d22, d12, d66 = e1 / q * i, e2 / q * i, nu12 * e2 / q * i, g12 * i
    s1, s2 = 5 / 6 * h * g13, 5 / 6 * h * g23
    x, y = m * math.pi / a, n * math.pi / b
    k11, k12, k22 = d11 * x * x + d66 * y * y + s1, (d12 + d66) * x * y, d66 * x * x + d22 * y * y + s2
    r1, r2 = s1 * x, s2 * y
    det = k11 * k22 - k12**2
    return s1 * x * x + s2 * y * y - (r1 * (k22 * r1 - k12 * r2) + r2 * (k11 * r2 - k12 * r1)) / det


def plate(exe: Path, folder: Path, kind: str, ply90: bool, h: float) -> None:
    a, b, nx, ny = 10.0, 8.0, 40, 32
    points, elements = grid(kind, nx, ny, a, b)
    axes = ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]) if ply90 else ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
    base = deck(kind, points, elements, h, PLY, axes) + ["*BOUNDARY"]
    for k, (x, y, _) in enumerate(points):
        n = k + 1
        if x in (0.0, a) or y in (0.0, b):
            base.append(f"{n},3,3")
        if x in (0.0, a):
            base.append(f"{n},4,4")
        if y in (0.0, b):
            base.append(f"{n},5,5")
        if x == 0.0:
            base.append(f"{n},1,1")
    base.append("1,2,2")
    centre = 1 + nx // 2 + (nx + 1) * (ny // 2)
    name = f"{kind} plate h={h}, ply at {90 if ply90 else 0} deg"

    dat = solve(exe, folder, f"plate_{kind}_{int(ply90)}",
                base + ["*STEP", "*STATIC", "*DLOAD", "E,P1,1.", "*NODE PRINT,NSET=N", "U", "*END STEP"])
    w = abs(table(dat, "displacements")[centre][2])
    exact = sum(16 / (math.pi**2 * m * n) / plate_stiffness(a, b, h, ply90, m, n)
                * math.sin(m * math.pi / 2) * math.sin(n * math.pi / 2)
                for m in range(1, 60, 2) for n in range(1, 60, 2))
    check(abs(w / exact - 1) < 0.01, f"{name}: centre deflection / series solution {w / exact:.4f}")

    if h > 0.2:
        return
    # Several modes: with one requested mode the eigenvalue solver may miss
    # the lowest one, also for the expanded elements.
    lines = base + ["*STEP", "*BUCKLE", "4", "*CLOAD"]
    for j in range(ny + 1):
        lines.append(f"{(nx + 1) * (j + 1)},1,{-b / ny * (0.5 if j in (0, ny) else 1.0):.12g}")
    dat = solve(exe, folder, f"buckle_{kind}_{int(ply90)}", lines + ["*END STEP"])
    factor = float(re.search(r"\n\s+1\s+([\d.E+-]+)", dat[dat.index("B U C K L I N G"):]).group(1))
    exact = min(plate_stiffness(a, b, h, ply90, m, n) / (m * math.pi / a) ** 2
                for m in range(1, 9) for n in range(1, 9))
    check(abs(factor / exact - 1) < 0.02, f"{name}: buckling load / series solution {factor / exact:.4f}")


def cantilever(exe: Path, folder: Path, kind: str, constants: tuple[float, ...], degrees: float | None,
               nlgeom: bool, force: float = 6.0) -> Vector:
    length, width, thick, nx, ny = 50.0, 10.0, 0.5, 40, 8
    points, elements = grid(kind, nx, ny, length, width)
    if kind == "S8R":
        nx, ny = 20, 4
        ids: dict[tuple[int, int], int] = {}
        points = []
        for j in range(2 * ny + 1):
            for i in range(2 * nx + 1):
                if not (i % 2 and j % 2):
                    points.append([length * i / 2 / nx, width * j / 2 / ny, 0.0])
                    ids[i, j] = len(points)
        elements = [tuple(ids[i + p, j + q] for p, q in
                          ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)))
                    for j in range(0, 2 * ny, 2) for i in range(0, 2 * nx, 2)]
    axes = None
    if degrees is not None:
        c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
        axes = ([c, s, 0.0], [-s, c, 0.0])
    lines = deck(kind, points, elements, thick, constants, axes) + ["*BOUNDARY"]
    lines += [f"{k + 1},1,6" for k, p in enumerate(points) if p[0] == 0.0]
    lines += ["*STEP,NLGEOM,INC=200" if nlgeom else "*STEP", "*STATIC", "0.1,1.,1e-5,0.1" if nlgeom else "1.,1."]
    tip = [k + 1 for k, p in enumerate(points) if p[0] == length]
    weights = [1.0] * len(tip)
    if kind == "S8R":
        weights = [4.0 if k % 2 else 2.0 for k in range(len(tip))]
    weights[0] /= 2
    weights[-1] /= 2
    lines += ["*CLOAD"] + [f"{n},3,{force * w / sum(weights):.12g}" for n, w in zip(tip, weights)]
    lines += ["*NODE PRINT,NSET=N,FREQUENCY=1000", "U", "*END STEP"]
    job = f"strip_{kind}_{len(constants)}_{int(nlgeom)}"
    u = table(solve(exe, folder, job, lines), "displacements")
    return u[tip[0]][:3] + u[tip[-1]][:3]


def compare(name: str, value: Vector, reference: Vector, tolerance: float) -> None:
    size = max(map(abs, reference))
    error = max(abs(a - b) for a, b in zip(value, reference)) / size
    check(error < tolerance, f"{name}: tip displacement {size:.4g}, twist {reference[5] - reference[2]:.4g}, "
                             f"difference {error:.1e}")


def checks(exe: Path, folder: Path, kind: str) -> None:
    for degrees in (0.0, 30.0, 90.0, -45.0):
        off_axis(exe, folder, kind, degrees, False)
    off_axis(exe, folder, kind, 30.0, True)
    for ply90 in (False, True):
        plate(exe, folder, kind, ply90, 0.8)
        plate(exe, folder, kind, ply90, 0.2)
    g = 70000 / 2.6
    for nlgeom in (False, True):
        step = "NLGEOM" if nlgeom else "linear"
        compare(f"{kind} {step} isotropic as engineering constants",
                cantilever(exe, folder, kind, (70000.0,) * 3 + (0.3,) * 3 + (g,) * 3, 30.0, nlgeom),
                cantilever(exe, folder, kind, (70000.0, 0.3), None, nlgeom), 1e-5)
        compare(f"{kind} {step} strip with ply at 30 deg against S8R",
                cantilever(exe, folder, kind, PLY, 30.0, nlgeom),
                cantilever(exe, folder, "S8R", PLY, 30.0, nlgeom), 0.02)
    points, elements = grid(kind, 2, 1, 2.0, 1.0)
    tips = []
    for name, axes in (("normal", ([0.0, 0.0, 1.0], [0.0, 1.0, 0.0])), ("plane", ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]))):
        lines = deck(kind, points, elements, 0.1, PLY, axes)
        lines += ["*BOUNDARY", "1,1,6", "4,1,6", "*STEP", "*STATIC", "*CLOAD", "3,3,1.",
                  "*NODE PRINT,NSET=N", "U", "*END STEP"]
        tips.append(table(solve(exe, folder, f"axis_{name}", lines), "displacements")[3][2])
    check(abs(tips[0] / tips[1] - 1) < 1e-6, f"{kind} first axis along the shell normal: third axis is used")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx-lamina-") as temp:
        folder = Path(temp)
        for kind in ("S3", "S4"):
            checks(exe, folder, kind)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
