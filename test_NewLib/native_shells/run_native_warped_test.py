#!/usr/bin/env python3
"""Check native S3 and S4 on warped shells against published reference solutions.

Linear: MacNeal-Harder twisted beam (thick and thin) and a pinched hemisphere
with a distorted mesh. Nonlinear: the hemisphere at P=400, compared with the
converged result of Ko, Lee and Bathe, Comput. Struct. 185 (2017) 1-14,
Fig. 18. A membrane-sized drilling stiffness gives -uA of 5.1 for S4 (8x8)
and 6.1 for S3 (12x12) instead of 8.15.

OFFSET: a twisted strip under self-weight must deflect the same with its nodes
on the midsurface or on either face. In NLGEOM the remaining difference is
proportional to offset times curvature (2% here).
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path

Point = tuple[float, float, float]


def grid(nx: int, ny: int, shape) -> tuple[list[Point], list[tuple[int, ...]]]:
    points = [shape(i / nx, j / ny) for j in range(ny + 1) for i in range(nx + 1)]
    quads = [(a, a + 1, a + nx + 2, a + nx + 1)
             for j in range(ny) for i in range(nx) for a in (1 + i + (nx + 1) * j,)]
    return points, quads


def solve(exe: Path, folder: Path, kind: str, job: str, mesh, thick: float, elastic: tuple[float, float],
          fixed: list[tuple[int, int, int]], loads: list[tuple[int, int, float]],
          step: list[str], offset: float = 0.0) -> dict[int, list[float]]:
    points, elements = mesh
    if kind == "S3":
        elements = [t for a, b, c, d in elements for t in ((a, b, c), (a, c, d))]
    job = f"{kind}_{job}"
    lines = ["*NODE,NSET=N"] + [f"{n + 1},{x:.12g},{y:.12g},{z:.12g}"
                                for n, (x, y, z) in enumerate(points)]
    lines += [f"*ELEMENT,TYPE={kind},ELSET=E"]
    lines += [f"{k + 1}," + ",".join(map(str, q)) for k, q in enumerate(elements)]
    lines += ["*SHELL SECTION,ELSET=E,MATERIAL=M,FORM={}".format("MITC4+" if kind == "S4" else "MITC3+") + f",OFFSET={offset}", f"{thick}",
              "*MATERIAL,NAME=M", "*ELASTIC", f"{elastic[0]},{elastic[1]}", "*DENSITY", "1.", "*BOUNDARY"]
    lines += [f"{n},{a},{b}" for n, a, b in fixed] + step + (["*CLOAD"] if loads else [])
    lines += [f"{n},{d},{f:.12g}" for n, d, f in loads]
    lines += ["*NODE PRINT,NSET=N", "U", "*END STEP", ""]
    (folder / f"{job}.inp").write_text("\n".join(lines))
    result = subprocess.run([str(exe), job], cwd=folder, capture_output=True,
                            text=True, check=False, timeout=900)
    if result.returncode or "Job finished" not in result.stdout:
        raise AssertionError(f"{job} failed: {result.stdout[-1500:]}")
    table = (folder / f"{job}.dat").read_text().split("displacements")[-1]
    return {int(f[0]): [float(v) for v in f[1:]] for f in map(str.split, table.splitlines())
            if f and re.fullmatch(r"\d+", f[0])}


def check(name: str, value: float, reference: float, tolerance: float) -> None:
    ratio = value / reference
    if abs(ratio - 1) > tolerance:
        raise AssertionError(f"{name}: {value:.6g}, reference {reference:.6g} (ratio {ratio:.4f})")
    print(f"PASS {name}: ratio to reference {ratio:.4f}")


def twisted(exe: Path, folder: Path, kind: str, thick: float, reference: tuple[float, float]) -> None:
    nx, ny = 48, 8

    def shape(x: float, y: float) -> Point:
        angle, w = math.pi / 2 * x, 1.1 * (y - 0.5)
        return 12 * x, w * math.cos(angle), w * math.sin(angle)

    mesh = grid(nx, ny, shape)
    root = [(1 + (nx + 1) * j, 1, 6) for j in range(ny + 1)]
    tip = [(nx + 1) * (j + 1) for j in range(ny + 1)]
    total = 1.0 if thick > 0.1 else 1e-6
    for name, dof, ref in (("in-plane", 3, reference[0]), ("out-of-plane", 2, reference[1])):
        loads = [(n, dof, total / ny * (0.5 if n in (tip[0], tip[-1]) else 1)) for n in tip]
        u = solve(exe, folder, kind, f"twist_{dof}_{int(thick * 1e4)}", mesh, thick, (29e6, 0.22),
                  root, loads, ["*STEP", "*STATIC"])
        check(f"{kind} linear twisted beam t={thick} {name}", u[tip[ny // 2]][dof - 1], ref, 0.03)


def hemisphere(exe: Path, folder: Path, kind: str, n: int, distortion: float, force: float,
               step: list[str], job: str) -> tuple[float, float]:
    def warp(t: float, amount: float) -> float:
        return t + amount * t * (1 - t)

    def shape(x: float, y: float) -> Point:
        a = warp(x, distortion * (1 - 2 * y))
        b = warp(y, distortion * (1 - 2 * x))
        p, t = math.radians(90 * a), math.radians(72 * b)
        return (10 * math.cos(t) * math.cos(p), 10 * math.cos(t) * math.sin(p),
                10 * math.sin(t))

    fixed = [(1, 3, 3)]
    for k in range(n + 1):
        left, right = 1 + (n + 1) * k, (n + 1) * (k + 1)
        fixed += [(left, d, d) for d in (2, 4, 6)] + [(right, d, d) for d in (1, 5, 6)]
    u = solve(exe, folder, kind, job, grid(n, n, shape), 0.04, (6.825e7, 0.3), fixed,
              [(1, 1, -force / 2), (n + 1, 2, force / 2)], step)
    return -u[1][0], u[n + 1][1]


def twisted_offset(exe: Path, folder: Path, kind: str, nlgeom: bool) -> None:
    nx, ny, thick, rate = 24, 4, 0.32, math.pi / 24
    tip = (nx + 1) * (ny // 2 + 1)
    root = [(1 + (nx + 1) * j, 1, 6) for j in range(ny + 1)]
    step = ["*STEP,NLGEOM,INC=200", "*STATIC", "0.1,1.,1e-5,0.1"] if nlgeom else ["*STEP", "*STATIC"]
    step += ["*DLOAD", f"E,GRAV,{2500 if nlgeom else 1}.,0.,1.,0."]
    middle = []
    for offset in (0.0, 0.5, -0.5):
        def shape(x: float, y: float) -> Point:
            a, w = rate * 12 * x, 1.1 * (y - 0.5)
            s = offset * thick / math.sqrt(1 + (rate * w) ** 2)
            return (12 * x - s * rate * w, w * math.cos(a) - s * math.sin(a),
                    w * math.sin(a) + s * math.cos(a))

        u = solve(exe, folder, kind, f"twistoff_{int(nlgeom)}_{int(10 * offset)}".replace("-", "m"),
                  grid(nx, ny, shape), thick, (29e6, 0.22), root, [], step, offset)[tip]
        # The tip normal is -y; rotate the vector from the node to the midsurface.
        d, r = (0.0, offset * thick, 0.0), u[3:]
        t = math.sqrt(sum(v * v for v in r))
        a, b = (math.sin(t) / t, (1 - math.cos(t)) / t**2) if nlgeom else (1.0, 0.0)

        def cross(p, q):
            return [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]

        c = cross(r, d)
        middle.append([v + a * e + b * f for v, e, f in zip(u, c, cross(r, c))])
    size = max(map(abs, middle[0]))
    error = max(abs(p - q) for m in middle[1:] for p, q in zip(m, middle[0])) / size
    name = f"{kind} {'NLGEOM' if nlgeom else 'linear'} twisted strip with OFFSET"
    if error > (0.02 if nlgeom else 0.01):
        raise AssertionError(f"{name}: midsurface deflection differs by {error:.2%}")
    print(f"PASS {name}: midsurface deflection {size:.4g}, difference {error:.2%}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", required=True, type=Path)
    exe = parser.parse_args().ccx.resolve()
    with tempfile.TemporaryDirectory(prefix="ccx-mitc4p-warped-") as temp:
        folder = Path(temp)
        for kind, n in (("S3", 12), ("S4", 8)):
            twisted(exe, folder, kind, 0.32, (5.424e-3, 1.754e-3))
            twisted(exe, folder, kind, 0.0032, (5.256e-3, 1.294e-3))
            u, _ = hemisphere(exe, folder, kind, 16, 0.6, 2.0, ["*STEP", "*STATIC"], "linear")
            check(f"{kind} linear hemisphere, distorted 16x16 mesh", u, 0.0940, 0.03)
            u, v = hemisphere(exe, folder, kind, n, 0.0, 400.0,
                              ["*STEP,NLGEOM,INC=500", "*STATIC", "0.05,1.,1e-6,0.05"], "nl")
            check(f"{kind} NLGEOM hemisphere {n}x{n}, P=400, -uA", u, 8.15, 0.04)
            check(f"{kind} NLGEOM hemisphere {n}x{n}, P=400, vB", v, 4.07, 0.04)
            for nlgeom in (False, True):
                twisted_offset(exe, folder, kind, nlgeom)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
